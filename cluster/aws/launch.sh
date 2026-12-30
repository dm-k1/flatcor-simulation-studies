#!/bin/bash
## =====================================================================
##  Starts one run on one AWS spot machine. This costs money from the
##  moment it prints an instance id, until that machine is gone.
##
##    launch.sh <settings file>          start it, and print its id
##    launch.sh <settings file> check    only ask AWS if it would be allowed
##
##  The settings are in a file like settings.example. It fills them in in
##  user-data.sh, which does the run on the machine and shuts it down; the
##  machine then deletes itself. The machine types are tried in their order,
##  because AWS does not always have each of them.
## =====================================================================
settings=$1
if [ ! -f "$settings" ]; then
  echo "usage: launch.sh <settings file> [check]" >&2
  exit 2
fi
# shellcheck source=cluster/aws/settings.example
. "$settings"

user_data=$(cat "$(dirname "$0")/user-data.sh")
for name in BUCKET RUN_NAME SMOKE REPOSITORY CHECKOUT STUDIES MAX_HOURS; do
  if [ -z "${!name+set}" ]; then
    echo "Not in $settings: $name" >&2
    exit 2
  fi
  user_data=${user_data//__${name}__/"${!name}"}
done
for name in REGION ROLE MACHINES DISK_GB; do
  if [ -z "${!name}" ]; then
    echo "Not in $settings: $name" >&2
    exit 2
  fi
done

only_check=()
[ "$2" = "check" ] && only_check=(--dry-run)

# the newest Amazon Linux 2023
image=resolve:ssm:/aws/service/ami-amazon-linux-latest
image=$image/al2023-ami-kernel-default-x86_64
spot=SpotInstanceType=one-time,InstanceInterruptionBehavior=terminate
disk="VolumeSize=$DISK_GB,VolumeType=gp3,DeleteOnTermination=true"
failed=""

for machine in $MACHINES; do
  answer=$(aws ec2 run-instances --region "$REGION" \
    ${only_check[@]+"${only_check[@]}"} \
    --instance-type "$machine" --count 1 \
    --image-id "$image" \
    --instance-market-options "MarketType=spot,SpotOptions={$spot}" \
    --instance-initiated-shutdown-behavior terminate \
    --iam-instance-profile "Name=$ROLE" \
    --metadata-options HttpTokens=required \
    --block-device-mappings "DeviceName=/dev/xvda,Ebs={$disk}" \
    --tag-specifications \
    "ResourceType=instance,Tags=[{Key=Name,Value=$RUN_NAME}]" \
    --user-data "$user_data" \
    --query 'Instances[0].InstanceId' --output text 2>&1)
  case "$answer" in
    i-*)
      echo "$answer"
      exit 0 ;;
    *DryRunOperation*)
      echo "$machine: allowed"
      continue ;;
  esac
  echo "$machine: $answer" >&2
  failed=yes
done
[ "$2" = "check" ] && [ -z "$failed" ]
