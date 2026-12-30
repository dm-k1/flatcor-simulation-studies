#!/bin/bash
## =====================================================================
##  Keeps one AWS run going while AWS takes spot machines back
##
##    keep_running.sh <settings file> <instance id>
##
##  Run on your own computer, in the background, while a run is on AWS
##  (it needs the computer awake and the AWS login valid). Every 2 minutes
##  it looks at the run's machine. While it runs, nothing happens. When it
##  is gone, the end of the run's log in S3 (s3://<bucket>/<run name>/run.log,
##  written by user-data.sh) says why:
##
##    "run.R exited with status 0"      the run finished: stop
##    status 124 or 137                     it reached MAX_HOURS: stop, because
##                                          a new machine would spend as much
##                                          again
##    status 1 and R's "Execution halted"   run.R stopped on an error in
##                                          the code: stop and show the log,
##                                          since a new machine would only
##                                          stop on the same error
##    "No image for this environment"      user-data.sh found no published
##                                          image for the commit's renv.lock and
##                                          Dockerfile (cluster/image_tag.sh):
##                                          stop, as for an error
##    "User data not filled in", "Cannot
##    download the code", "No such commit"  the user data is wrong: stop, as
##                                          for an error
##    anything else, or no status           AWS took the machine back (or it
##                                          stopped another way): launch a
##                                          new one with launch.sh and the
##                                          same settings, so the same
##                                          RUN_NAME: it continues from the
##                                          batches in S3
##
##  At most 12 new machines.
## =====================================================================
settings=$1
id=$2
if [ ! -f "$settings" ] || [ -z "$id" ]; then
  echo "usage: keep_running.sh <settings file> <instance id>" >&2
  exit 2
fi
# shellcheck source=cluster/aws/settings.example
. "$settings"
wait_seconds=${KEEPER_WAIT_SECONDS:-120} # shorter only when testing
new_machines=0

say() { # <message>
  echo "$(date +%H:%M) $RUN_NAME: $1"
}

## no new machine: say why, show the end of the log, and stop
stop_looking() { # <exit status> <message>
  say "$2"
  printf '%s\n' "$log" | tail -40
  exit "$1"
}

in_log() { # <pattern>
  printf '%s\n' "$log" | grep -a -q "$1"
}

## why is the machine gone? Returns only when a new one can go on with the run
read_the_end() {
  log=$(aws s3 cp --region "$REGION" \
    "s3://$BUCKET/$RUN_NAME/run.log" - 2>/dev/null)
  # as user-data.sh wrote it; empty when there is none
  status=$(printf '%s\n' "$log" |
    grep -a -o "run.R exited with status [0-9]*" |
    tail -1 |
    grep -o "[0-9]*$")
  case "$status" in
    0) stop_looking 0 "finished" ;;
    124|137) stop_looking 1 "stopped after MAX_HOURS; not launching again" ;;
    1)
      in_log "Execution halted" &&
        stop_looking 1 "run.R stopped on an error; not launching again" ;;
  esac
  in_log "User data not filled in\|Cannot download the code" &&
    stop_looking 1 "the user data is wrong; not launching again"
  in_log "No such commit or branch" &&
    stop_looking 1 "the user data is wrong; not launching again"
  in_log "No image for this environment" &&
    stop_looking 1 "no image for this commit's environment; not launching again"
  [ $new_machines -ge 12 ] &&
    stop_looking 1 "stopped again after 12 new machines: leaving it"
}

## prints the new instance id, or nothing. The spot limit can take a few
## minutes to free up
launch() {
  local new
  for _ in {1..20}; do
    new=$("$(dirname "$0")/launch.sh" "$settings" 2>/dev/null | grep '^i-')
    if [ -n "$new" ]; then
      echo "$new"
      return
    fi
    sleep 60
  done
}

while true; do
  state=$(aws ec2 describe-instances --region "$REGION" --instance-ids "$id" \
    --query 'Reservations[0].Instances[0].State.Name' --output text 2>/dev/null)
  case "$state" in
    running|pending|"") ;; # "" = AWS not reachable: try again next time
    shutting-down|stopping) ;; # the log is still being copied: look next time
    *)
      read_the_end
      say "$id is $state without finishing (status: ${status:-none})"
      new=$(launch)
      if [ -n "$new" ]; then
        new_machines=$((new_machines + 1))
        id=$new
        say "new machine $id ($new_machines of at most 12)"
      else
        say "no machine after 20 tries; trying again later"
      fi ;;
  esac
  sleep "$wait_seconds"
done
