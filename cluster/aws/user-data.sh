#!/bin/bash
## =====================================================================
##  A run on one AWS EC2 instance (Amazon Linux 2023), as user data
##
##  Runs the studies in the published image, copies the log and the
##  results to S3, and shuts the instance down; launched with shutdown
##  behaviour "terminate", it then deletes itself. After MAX_HOURS it stops
##  the run, finished or not, and does the same. launch.sh starts it;
##  cluster/README.md, "On AWS".
##
##  A spot instance can be taken back by AWS at any moment, and its disk
##  with it. So a real run copies the finished batches to S3 every minute, and
##  every few seconds once AWS has warned that it takes the instance back, 2
##  minutes ahead. It starts by copying back what an earlier instance with the
##  same RUN_NAME left there: launched again after an interruption, it
##  continues where that one was, losing at most about a minute of work. (The
##  smoke test always starts from scratch.)
##
##  Set per run (launch.sh fills them in; a value left as
##  __NAME__ stops the run before anything else, saying which):
##    BUCKET      the S3 bucket for the log and the results
##    RUN_NAME    a folder in the bucket for this run
##    SMOKE       1 for the smoke test, 0 for a real run
##    REPOSITORY  where to download the code from (a git address, as
##                https://github.com/dm-k1/flatcor-simulation-studies.git)
##    CHECKOUT    which version of it to run: a commit (or a branch); every
##                machine of a run should run the same commit, so pin one
##    STUDIES     what to give run.R: "" for all studies, some of them as
##                "1b 3b", or "estimate"; the smoke test always runs all
##    MAX_HOURS   the safety cutoff
## =====================================================================
BUCKET="__BUCKET__"
RUN_NAME="__RUN_NAME__"
SMOKE="__SMOKE__"
REPOSITORY="__REPOSITORY__"
CHECKOUT="__CHECKOUT__"
STUDIES="__STUDIES__"
MAX_HOURS="__MAX_HOURS__"

run_in_s3="s3://$BUCKET/$RUN_NAME"
LOG=/var/log/flatcor-run.log
exec > "$LOG" 2>&1
set -x

## the log so far
copy_log() {
  aws s3 cp "$LOG" "$run_in_s3/run.log" --only-show-errors || true
}

## every value filled in, or stop here (cluster/aws/keep_running.sh then
## stops too, instead of launching new machines that would stop the same way)
unfilled=""
for name in BUCKET RUN_NAME SMOKE REPOSITORY CHECKOUT STUDIES MAX_HOURS; do
  case "${!name}" in __*__) unfilled="$unfilled $name" ;; esac
done
if [ -n "$unfilled" ]; then
  echo "User data not filled in:$unfilled"
  case "$BUCKET" in
    __*__) ;; # nowhere to copy it to
    *) copy_log ;;
  esac
  shutdown -h now
  exit 1
fi

## the run itself stops after MAX_HOURS (below). If that fails too, the
## machine shuts down 20 minutes later, whatever happens
shutdown -h "+$((MAX_HOURS * 60 + 20))"

## over the log of an earlier run with this name: its "exited with status 0"
## would tell keep_running.sh that this run is finished too
copy_log

## whatever happens below: copy the log and the results to S3, then shut down
finish() {
  local folder=. project part
  cd /opt/flatcor-simulation-studies 2>/dev/null || true
  [ "$SMOKE" = "1" ] && folder=cache/smoke
  # first stop the copies in the background: an older one must not end last
  [ -n "$copying" ] && kill "$copying" && wait "$copying"
  [ "$SMOKE" = "1" ] || backup_batches
  for project in "$folder"/project_*; do
    for part in results progress; do
      aws s3 sync "$project/$part" \
        "$run_in_s3/$(basename "$project")/$part" --only-show-errors || true
    done
  done
  aws s3 sync "$folder/cache/logs" "$run_in_s3/logs" --only-show-errors || true
  copy_log
  shutdown -h now
}
trap finish EXIT

## a folder of the running study to S3, from a snapshot. The scheduler replaces
## a whole file at once, but the copy notes its size first and reads it later:
## of a file that was replaced by a longer one in between, only the first part
## would arrive. The snapshot is made of hard links, so it takes no space and
## keeps the old file. Not the lock of a running study (.running): a next
## instance would wait for this one to give a sign of life
copy_snapshot() { # <folder> <where in S3>
  local snapshot=../snapshot
  rm -rf "$snapshot"
  # a temporary file (.partial) can be gone before it is linked
  cp -al "$1" "$snapshot" 2> /dev/null
  aws s3 sync "$snapshot" "$2" \
    --exclude "*.partial" --exclude "*.running" --only-show-errors || true
}

backup_batches() {
  local project
  for project in project_*; do
    copy_snapshot "$project/batches" "$run_in_s3/$project/batches"
  done
}

## for look_at_run.sh: how far the run is, and how busy the machine
copy_progress() {
  local folder=. project
  [ "$SMOKE" = "1" ] && folder=cache/smoke
  for project in "$folder"/project_*; do
    [ -d "$project/progress" ] &&
      copy_snapshot "$project/progress" \
        "$run_in_s3/$(basename "$project")/progress"
  done
  describe_machine > ../machine.txt
  aws s3 cp ../machine.txt "$run_in_s3/machine.txt" --only-show-errors || true
}

## one line, such as "14 of 16 cores busy, 13 of 61 GB memory, 7 of 40 GB disk"
describe_machine() {
  local before after
  before=$(cpu_seconds)
  sleep 1
  after=$(cpu_seconds)
  echo "$before $after" | awk -v cores="$(nproc)" '{
    busy = $3 - $1; idle = $4 - $2; all = busy + idle
    printf "%.0f of %d cores busy, ", all ? cores * busy / all : 0, cores }'
  free -g | awk '/^Mem/ {printf "%d of %d GB memory, ", $2 - $7, $2}'
  df -BG --output=used,size / | tail -1 | tr -d G |
    awk '{printf "%d of %d GB disk\n", $1, $2}'
}

## of all cores together, since the start: busy, and idle (also when it waits
## for the disk)
cpu_seconds() {
  awk '/^cpu / {print $2 + $3 + $4 + $7 + $8 + $9, $5 + $6}' /proc/stat
}

## has AWS warned that it takes this instance back? Without a warning the
## address does not exist
taken_back_soon() {
  local metadata=http://169.254.169.254/latest token
  token=$(curl -sf --max-time 2 -X PUT "$metadata/api/token" \
    -H "X-aws-ec2-metadata-token-ttl-seconds: 60") &&
    curl -sf --max-time 2 -o /dev/null -H "X-aws-ec2-metadata-token: $token" \
      "$metadata/meta-data/spot/instance-action"
}

## the compiled models, for the next instance of this run: compiling takes
## minutes with one core. One file per image and kind of processor, so an
## instance never gets those of another. A tar file, because S3 keeps no dates,
## by which a model is seen to be up to date, and no right to run a file
models_in_s3() {
  local processor
  processor=$(sed -n 's/^model name[^:]*: *//p' /proc/cpuinfo |
    head -1 |
    tr -cs 'A-Za-z0-9\n' '-')
  echo "$run_in_s3/models/${IMAGE##*:}-$processor.tar"
}

## none there, or not complete: then they are compiled as always
get_models() {
  mkdir -p cache
  # looking first keeps the copy's "fatal error" out of the log of a first run
  if aws s3 ls "$(models_in_s3)" > /dev/null &&
    aws s3 cp "$(models_in_s3)" models.tar --only-show-errors &&
    tar -xf models.tar -C cache; then
    echo "using the models that an earlier instance compiled"
  else
    echo "no compiled models in S3 for this image and processor: compiling them"
    rm -rf cache/flatcor_models
  fi
  rm -f models.tar
}

put_models() {
  tar -cf models.tar -C cache flatcor_models &&
    aws s3 cp models.tar "$(models_in_s3)" --only-show-errors
  rm -f models.tar
}

## in the background during a run, one copy after the other. Of the smoke test
## only its progress
keep_copying() {
  set +x # or every look is in the log
  # bash does this only after the command that runs, so a copy is finished first
  trap 'exit 0' TERM
  local last=$SECONDS warned="" models=""
  grep -q "^using the models" "$LOG" && models=there
  while true; do
    sleep 5
    copy_progress
    [ "$SMOKE" = "1" ] && continue
    if [ -z "$warned" ] && taken_back_soon; then
      warned=yes
      echo "AWS takes this instance back in 2 minutes: copying all the time"
    fi
    # a study's progress is written when all models are compiled
    if [ -z "$models" ] &&
      compgen -G "project_*/progress/*.csv" > /dev/null; then
      put_models
      models=there
    fi
    if [ -n "$warned" ] || [ $((SECONDS - last)) -ge 60 ]; then
      backup_batches
      last=$SECONDS
    fi
    [ -n "$warned" ] && copy_log
  done
}

## it cannot start: say why, for keep_running.sh and look_at_run.sh
cannot_start() { # <why>
  echo "$1"
  exit 1
}

## Docker, git and the code, from where the launch says, at the version it says
dnf install -y docker git
systemctl start docker
git clone "$REPOSITORY" /opt/flatcor-simulation-studies ||
  cannot_start "Cannot download the code from $REPOSITORY"
cd /opt/flatcor-simulation-studies || exit 1
git checkout --quiet "$CHECKOUT" ||
  cannot_start "No such commit or branch: $CHECKOUT"
git log --oneline -1

## the image built for this checkout's environment (cluster/image_tag.sh); a
## commit whose environment has no published image stops here
IMAGE="ghcr.io/dm-k1/flatcor-simulation-studies:$(cluster/image_tag.sh)"
docker pull "$IMAGE" ||
  cannot_start "No image for this environment: $IMAGE"

## a real run: first what an earlier instance of this run left, then copies
## while it runs
copying=""
if [ "$SMOKE" != "1" ]; then
  for project in project_*; do
    aws s3 sync "$run_in_s3/$project/batches" "$project/batches" \
      --only-show-errors
    # the copy makes the folder, also when there is nothing in S3
    [ -n "$(ls -A "$project/batches")" ] &&
      echo "continuing from the batches of $project in S3"
  done
  get_models
fi
keep_copying &
copying=$!

## the run. After MAX_HOURS it is told to stop, and its status is 124
## (--init: without it R would not hear that)
echo "cores: $(nproc)"
if [ "$SMOKE" = "1" ]; then
  timeout --kill-after=60 "${MAX_HOURS}h" \
    docker run --rm --init -v "$PWD":/project "$IMAGE" Rscript ci/smoke_test.R
else
  # shellcheck disable=SC2086  # STUDIES is a list of words on purpose
  timeout --kill-after=60 "${MAX_HOURS}h" \
    docker run --rm --init -v "$PWD":/project "$IMAGE" Rscript run.R $STUDIES
fi
echo "run.R exited with status $?"
