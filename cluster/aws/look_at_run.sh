#!/bin/bash
## =====================================================================
##  What is a run on AWS doing? Only looks, changes nothing
##
##    look_at_run.sh <settings file>          one look
##    look_at_run.sh <settings file> watch    follow it until it is over
##
##  How far the run is comes from SimScheduler's watch_progress(), so it needs R
##  on your own computer, with SimScheduler 0.3.0 or newer. The line above it is
##  what only AWS knows: is there a machine, and how busy is it? user-data.sh
##  copies what both need to S3 every few seconds.
##
##  It finds the machine by RUN_NAME, so it also follows a new machine after AWS
##  took one back. When there is none, the log in S3 says how the run ended.
##
##  Exit status: 0 looked, or the run finished; 1 the run stopped without
##  finishing; 2 wrong use; 3 AWS cannot be reached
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
run_in_s3="s3://$BUCKET/$RUN_NAME"
[ -t 1 ] || mode=once # the dashboard needs a terminal


## ---- What AWS knows ---------------------------------------------------------

## The files of the run, in $copy. Without --exact-timestamps, sync leaves out a
## file that changed but kept its size, such as one with only another time in it
fetch() {
  aws s3 sync --region "$REGION" "$run_in_s3" "$copy" --only-show-errors \
    --exact-timestamps \
    --exclude "*" --include "project_*/progress/*" --include machine.txt \
    2> /dev/null
}

has_progress() {
  compgen -G "$copy/project_*/progress/*.dcf" > /dev/null
}

## Sets `state`: running, finished, stopped, "no machine" (it was taken back, or
## did not start yet) or unreachable; and `line`, that says it in words
look() {
  local machine
  if ! machine=$(aws ec2 describe-instances --region "$REGION" \
    --filters "Name=tag:Name,Values=$RUN_NAME" \
    "Name=instance-state-name,Values=pending,running,shutting-down,stopping" \
    --query 'Reservations[].Instances[].[InstanceType,State.Name]' \
    --output text 2> /dev/null); then
    state=unreachable
    line="AWS cannot be reached, which says nothing about the run. Login"
    line="$line expired? aws login --profile ${AWS_PROFILE:-default}"
  elif [ -n "$machine" ]; then
    state=running
    line="$(echo "$machine" | tr '\t\n' '  ')| at most $MAX_HOURS hours"
    [ -f "$copy/machine.txt" ] && line="$line | $(cat "$copy/machine.txt")"
  else
    how_it_ended
  fi
}

how_it_ended() {
  local status
  log=$(aws s3 cp --region "$REGION" "$run_in_s3/run.log" - 2> /dev/null)
  status=$(printf '%s\n' "$log" |
    grep -a -o "^run.R exited with status [0-9]*" |
    tail -1 |
    grep -o "[0-9]*$")
  state=stopped
  case "$status" in
    0)
      state=finished
      line="FINISHED" ;;
    1) line="STOPPED on an error" ;;
    124|137) line="STOPPED: it reached MAX_HOURS" ;;
    *)
      if cannot_start; then
        line="STOPPED before the run began"
      else
        state="no machine"
        line="NO MACHINE: taken back, or not started yet"
      fi ;;
  esac
}

## What user-data.sh writes when it stops before the run
cannot_start() {
  printf '%s\n' "$log" | grep -a -q \
    -e "^User data not filled in" -e "^Cannot download the code" \
    -e "^No such commit or branch" -e "^No image for this environment"
}

show_end_of_log() {
  printf '%s\n' "$log" | grep -a -v '^+' | tail -12 | sed 's/^/  /'
}

stop_with_status() {
  case "$state" in
    stopped) exit 1 ;;
    unreachable) exit 3 ;;
    *) exit 0 ;;
  esac
}


## ---- On the screen ----------------------------------------------------------

## The first row is ours, and the dashboard gets the others: they are the
## scrolling region, and with origin mode (?6h) its "top of the screen" is the
## top of that region. 7 and 8 keep where the dashboard was writing, but not
## every terminal keeps the origin mode with it (that of VS Code does not)
write_first_row() { # <text>
  local rows columns
  read -r rows columns < <(stty size < /dev/tty)
  printf '\0337\033[?6l\033[2;%dr\033[1;1H\033[K%s\033[?6h\0338' \
    "$rows" "${1:0:$((columns - 1))}"
}

## An empty screen of its own (?1049h), so nothing old is around the dashboard
prepare_screen() {
  printf '\033[?1049h\033[2J\033[2;%dr\033[?6h' \
    "$(stty size < /dev/tty | cut -d' ' -f1)"
}

## All rows and the cursor again, and what was on the screen before
restore_screen() {
  printf '\033[?6l\033[r\033[?25h\033[?1049l'
}

show_once() {
  echo "$RUN_NAME: $line"
  has_progress &&
    (cd "$copy" && Rscript -e 'SimScheduler::watch_progress(once = TRUE)')
}

copy=$(mktemp -d) || exit 1
trap 'rm -rf "$copy"' EXIT
fetch
look

if [ "$mode" = once ]; then
  show_once
  case "$state" in finished|stopped) show_end_of_log ;; esac
  stop_with_status
fi

dashboard="" # its process
start_dashboard() {
  (cd "$copy" && exec Rscript -e 'SimScheduler::watch_progress()') &
  dashboard=$!
}

stop_dashboard() {
  if [ -n "$dashboard" ]; then
    kill "$dashboard" 2> /dev/null
    wait "$dashboard" 2> /dev/null
  fi
  restore_screen
}
trap 'stop_dashboard; exit 130' INT

prepare_screen
while [ "$state" != finished ] && [ "$state" != stopped ]; do
  # a machine needs some minutes before its run starts
  [ -z "$dashboard" ] && has_progress && start_dashboard
  write_first_row "$RUN_NAME: $line"
  sleep 3
  fetch
  look
done
sleep 3 # for the last files on the dashboard
stop_dashboard
show_once | sed '/^WHAT HAPPENED/,$d' # the end is enough
show_end_of_log
stop_with_status
