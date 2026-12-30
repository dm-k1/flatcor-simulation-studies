#!/bin/bash
## =====================================================================
##  What is a run on AWS doing? Only looks, changes nothing
##
##   look_at_run.sh <settings file>          one look
##   look_at_run.sh <settings file> watch    follow it until it is over: new
##                                           lines of the log as they come, and
##                                           below them the numbers of now
##
## It finds the machine by RUN_NAME, so it also follows a new machine after AWS
## took one back. When there is no machine, the log in S3 says how it ended.
##
## Exit status: 0 looked, or the run finished; 1 the run stopped without
## finishing; 2 wrong use; 3 AWS cannot be reached
##
## The time left comes from the progress files of SimScheduler: the datasets a
## task lacks, times how long one takes, divided over the workers. It can grow:
## a task that is not precise enough yet asks for more datasets
## =====================================================================
settings=$1
mode=${2:-once}
if [ ! -f "$settings" ] ||
  { [ "$mode" != once ] && [ "$mode" != watch ]; }; then
  echo "usage: look_at_run.sh <settings file> [watch]" >&2
  exit 2
fi
# shellcheck source=cluster/aws/settings.example
. "$settings"
export AWS_PAGER=""
wait_seconds=${LOOK_WAIT_SECONDS:-2} # between two looks, that take some seconds
kind=full
[ "$SMOKE" = 1 ] && kind=smoke
[ "$SMOKE" != 1 ] && [ "${STUDIES%% *}" = estimate ] && kind=estimate


## ---- On the machine ---------------------------------------------------------

## A line `@name value` for each number, and the new lines of the log after a |,
## without those of `set -x`. `seen`: how many lines were shown already
read -r -d '' on_machine << 'REMOTE'
log=/var/log/flatcor-run.log
busy() { awk '/^cpu /{print $2+$3+$4+$7+$8+$9, $5, $6}' /proc/stat; }
read -r b1 i1 w1 < <(busy)
sleep 2
read -r b2 i2 w2 < <(busy)
awk -v b=$((b2-b1)) -v i=$((i2-i1)) -v w=$((w2-w1)) -v n="$(nproc)" 'BEGIN {
  t = b + i + w; if (t == 0) t = 1
  printf "@cores %.0f of %d\n@disk_wait %.0f\n", n*b/t, n, n*w/t }'
free -g | awk '/^Mem/ {printf "@memory %d of %d GB\n", $2-$7, $2}'
df -BG --output=used,size / | tail -1 | tr -d G |
  awk '{printf "@disk %d of %d GB\n", $1, $2}'
awk '{printf "@up %d\n", $1}' /proc/uptime
python3 - "$kind" << 'PYTHON'
import csv, glob, os, sys
kind = sys.argv[1]
folder = "/opt/flatcor-simulation-studies/"
if kind == "smoke":
    folder += "cache/smoke/"
rows = []
for file in glob.glob(folder + "project_*/progress/*.csv"):
    with open(file, newline="") as f:
        rows += list(csv.DictReader(f))
workers = max(1, os.cpu_count() - 1)
def known(rows, column):
    return [float(r[column]) for r in rows if r[column] != "NA"]
def total(rows):
    hours = known(rows, "core_hours_left")
    return sum(hours), len(rows) - len(hours)
# an estimate stops after the first round. Of a task that had it, the hours left
# are those of the full run
now = rows
if kind == "estimate":
    now = [r for r in rows if r["status"] in ("waiting", "running")]
hours, unknown = total(now)
if not rows or unknown:
    print("@left unknown %d" % unknown)
elif hours == 0:
    print("@left 0")
else:
    print("@left %d" % (hours / workers * 3600))
if rows:
    print("@spent %.1f" % sum(known(rows, "core_hours")))
    done = {}
    for r in rows:
        study = r["study"].split("_")[0]
        datasets = int(float(r["asked_for"])) - int(r["still_needed"])
        done[study] = done.get(study, 0) + datasets
    print("@datasets %d" % sum(done.values()))
    print("@failed %d" % sum(int(r["failed"]) for r in rows))
    per_study = ["%s %d" % (study, n) for study, n in sorted(done.items())]
    print("@per_study " + ", ".join(per_study))
if rows and kind == "estimate":
    print("@full_run %.1f" % total(rows)[0])
PYTHON
lines=$(wc -l < $log)
echo "@seen $lines"
if [ "$seen" -lt 0 ]; then
  head -n "$lines" $log | grep -a -v '^+' | tail -12
else
  head -n "$lines" $log | tail -n +$((seen + 1)) | grep -a -v '^+' | tail -80
fi | tr '\r' '\n' | cut -c1-110 | sed 's/^/|/'
REMOTE

look_inside() { # <instance id>
  local script command status from=$seen
  [ "$1" = "$last_id" ] || from=-1
  # in base64, so no character in it needs care on the way
  script=$(printf 'kind=%s\nseen=%s\n%s' "$kind" "$from" "$on_machine" |
    base64 |
    tr -d '\n')
  command=$(aws ssm send-command --region "$REGION" --instance-ids "$1" \
    --document-name AWS-RunShellScript \
    --parameters "commands=[\"echo $script | base64 -d | bash\"]" \
    --query Command.CommandId --output text 2>/dev/null)
  if [ -z "$command" ]; then
    echo "It cannot be looked into (yet): it is starting or stopping"
    return
  fi
  for _ in {1..20}; do
    sleep "${LOOK_STEP_SECONDS:-1}"
    status=$(aws ssm get-command-invocation --region "$REGION" \
      --command-id "$command" --instance-id "$1" \
      --query Status --output text 2>/dev/null)
    case "$status" in Success|Failed|Cancelled|TimedOut) break ;; esac
  done
  if [ "$status" = Success ]; then
    aws ssm get-command-invocation --region "$REGION" \
      --command-id "$command" --instance-id "$1" \
      --query StandardOutputContent --output text
  else
    echo "No answer from inside the machine (${status:-none})"
  fi
}


## ---- From outside -----------------------------------------------------------

## How did it end? 0 finished, 1 stopped, 10 taken back: a new machine may come
how_it_ended() {
  local log status before
  # what user-data.sh writes when it stops before the run
  before="^User data not filled in\|^Cannot download the code"
  before="$before\|^No such commit or branch\|^No image for this environment"
  if ! log=$(aws s3 cp --region "$REGION" \
    "s3://$BUCKET/$RUN_NAME/run.log" - 2>&1); then
    case "$log" in
      *404*|*"Not Found"*|*NoSuchKey*)
        echo "No machine, and no log in S3: not started, or it only just was"
        return 10 ;;
    esac
    echo "Cannot read the log in S3: $log" >&2
    return 3
  fi
  status=$(printf '%s\n' "$log" |
    grep -a -o "^run.R exited with status [0-9]*" |
    tail -1 |
    grep -o "[0-9]*$")
  case "$status" in
    0) echo "FINISHED" ;;
    124|137) echo "STOPPED: it reached MAX_HOURS (status $status)" ;;
    "")
      if printf '%s\n' "$log" | grep -a -q "$before"; then
        echo "STOPPED before the run began"
      else
        echo "TAKEN BACK, or stopped from outside: the log has no end." \
          "keep_running.sh starts a new machine"
        return 10
      fi ;;
    1) echo "STOPPED on an error (status 1)" ;;
    *)
      echo "TAKEN BACK, or stopped from outside (status $status)." \
        "keep_running.sh starts a new machine"
      return 10 ;;
  esac
  printf '%s\n' "$log" |
    grep -a -v '^+' |
    tail -12 |
    cut -c1-110 |
    sed 's/^/  /'
  [ "$status" = 0 ]
}

look() { # 0: a machine is there. Otherwise as how_it_ended(), plus 20
  local machines id type state ended
  if ! machines=$(aws ec2 describe-instances --region "$REGION" \
    --filters "Name=tag:Name,Values=$RUN_NAME" \
    "Name=instance-state-name,Values=pending,running,shutting-down,stopping" \
    --query 'Reservations[].Instances[].[InstanceId,InstanceType,State.Name]' \
    --output text 2>&1); then
    echo "Cannot reach AWS. This says nothing about the run itself. If the" \
      "login expired: aws login --profile ${AWS_PROFILE:-default}"
    printf '%s\n' "$machines" | tail -1
    return 3
  fi
  if [ -z "$machines" ]; then
    how_it_ended
    ended=$?
    return $((ended + 20))
  fi
  [ "$(printf '%s\n' "$machines" | wc -l)" -gt 1 ] &&
    echo "WARNING: more than one machine with this name"
  while read -r id type state; do
    echo "@machine $id $type $state"
    [ "$state" = running ] && look_inside "$id" < /dev/null
  done <<< "$machines"
  return 0
}


## ---- On the screen ----------------------------------------------------------

in_hours() { # <seconds>
  printf '%d:%02d:%02d' $(($1 / 3600)) $(($1 % 3600 / 60)) $(($1 % 60))
}

number() { sed -n "s/^@$1 //p" "$numbers" | tail -1; } # <name>

## The time passed and left, from the last look and the seconds since then
clock() { # <seconds since then>
  local left unknown
  read -r left unknown < <(number left)
  printf '%s of at most %s:00:00, left: ' \
    "$(in_hours $(($(number up) + $1)))" "$MAX_HOURS"
  case "$left" in
    ""|unknown)
      printf 'not known yet'
      [ "${unknown:-0}" -gt 0 ] && printf ' (%s tasks not timed)' "$unknown" ;;
    0)
      if [ "$kind" = smoke ]; then
        printf 'the last checks'
      else
        printf 'almost done'
      fi ;;
    *)
      left=$((left - $1))
      [ $left -lt 0 ] && left=0
      printf 'about %s' "$(in_hours $left)" ;;
  esac
}

## SimScheduler writes to its log only when a group is done, and every ten
## minutes. So once a minute a line from its progress files
progress_line() {
  local datasets failed
  datasets=$(number datasets)
  failed=$(number failed)
  [ -z "$datasets" ] && return
  [ $((SECONDS - last_progress)) -lt 60 ] && [ -n "$last_datasets" ] && return
  printf '%s  %s datasets done' "$(date +%H:%M:%S)" "$datasets"
  [ -n "$last_datasets" ] && printf ' (+%s)' $((datasets - last_datasets))
  printf ', %s failed, %s core hours. Per study: %s\n' \
    "$failed" "$(number spent)" "$(number per_study)"
  last_datasets=$datasets
  last_progress=$SECONDS
}

## The numbers of now on one line, that is written over every second
now_line() {
  local line cores memory disk width
  cores=$(number cores | sed 's/ of /\//')
  memory=$(number memory)
  disk=$(number disk)
  width=$(tput cols 2>/dev/null || echo 120)
  if [ -z "$(number up)" ]; then
    line="[ no numbers yet, $(in_hours $((SECONDS - since))) ]"
  else
    line="[ $(clock $((SECONDS - since))) | $cores cores"
    line="$line | ${memory%% *} GB memory | ${disk%% *} GB disk ]"
  fi
  printf '\r\033[K%s' "${line:0:$((width - 1))}"
}

show_once() {
  local spent full
  echo "$RUN_NAME   $(date +%H:%M:%S)"
  sed -n 's/^@machine //p' "$numbers"
  if [ -n "$(number up)" ]; then
    echo "time         $(clock 0)"
    echo "cores busy   $(number cores)" \
      "(waiting for the disk: $(number disk_wait))"
    echo "memory       $(number memory)"
    echo "disk         $(number disk)"
    spent=$(number spent)
    full=$(number full_run)
    [ -n "$spent" ] && echo "core hours   $spent spent"
    [ -n "$(number datasets)" ] &&
      echo "datasets     $(number datasets) done, $(number failed) failed:" \
        "$(number per_study)"
    [ -n "$full" ] &&
      echo "full run     at least $full core hours more, as far as known now"
  fi
  grep -a -v '^@' "$numbers" | sed 's/^|/  /'
}

numbers=$(mktemp) && new=$(mktemp) || exit 1
trap 'rm -f "$numbers" "$new"' EXIT
last_id=""
seen=-1

if [ "$mode" = once ]; then
  look > "$numbers"
  result=$?
  show_once
  case $result in
    21) exit 1 ;;
    3|23) exit 3 ;;
    *) exit 0 ;;
  esac
fi

trap 'echo; exit 130' INT
since=0
unreachable=0
last_progress=0
last_datasets=""
last_message=""
terminal=no
[ -t 1 ] && terminal=yes
echo "$RUN_NAME, Ctrl-C stops only the looking"
while true; do
  look > "$new" &
  looking=$!
  while kill -0 $looking 2>/dev/null; do
    [ $terminal = yes ] && now_line
    sleep 1
  done
  wait $looking
  result=$?
  [ $terminal = yes ] && printf '\r\033[K'
  read -r id type _ < <(sed -n 's/^@machine //p' "$new" | tail -1)
  if [ -n "$id" ] && [ "$id" != "$last_id" ] &&
    grep -q '^@seen' "$new"; then
    echo "---- $(date +%H:%M:%S) machine $id, $type ----"
    last_id=$id
    last_datasets=""
  fi
  # what is not about the machine itself: only when it is something new
  message=$(grep -a -v '^[@|]' "$new")
  if [ "$message" != "$last_message" ]; then
    [ -n "$message" ] && printf '%s  %s\n' "$(date +%H:%M:%S)" "$message"
    last_message=$message
  fi
  sed -n 's/^|//p' "$new"
  # a look that failed leaves the numbers of the one before
  if grep -q '^@seen' "$new" || [ $result -ge 20 ]; then
    cp "$new" "$numbers"
    since=$SECONDS
    seen=$(number seen)
    seen=${seen:--1}
    progress_line
  fi
  case $result in
    20) exit 0 ;;
    21) exit 1 ;;
    3|23)
      unreachable=$((unreachable + 1))
      [ $unreachable -ge 10 ] && exit 3 ;;
    *) unreachable=0 ;;
  esac
  for ((i = 0; i < wait_seconds; i++)); do
    [ $terminal = yes ] && now_line
    sleep 1
  done
done
