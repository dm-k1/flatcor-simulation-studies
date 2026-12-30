#!/bin/sh
# Wait until the container image of this checkout is published. Only for a study
# that is tested in an image; without one, delete this file.
#
#   ci/wait_for_image.sh <image:tag> <branch> <commit>
#
# <commit> is the last commit of the branch. In a pull request that is not
# GITHUB_SHA, which is a temporary merge with main.
#
# When the image is there it returns at once. As long as any build of the branch
# is busy it waits: the build can belong to an earlier push. It fails when the
# build of this commit failed, or when after 5 looks there is no image and
# nothing is being built. Two looks are WAIT seconds apart (default 60): both
# workflows start together, so the first look can be too early. Needs GH_TOKEN
# and GITHUB_REPOSITORY, and image.yml as the workflow that builds.
set -e
image=$1
branch=$2
commit=$3
looks=0
while ! docker manifest inspect "$image" > /dev/null 2>&1; do
  # When GitHub does not answer: the same as no build, so look again
  build=$(gh run list -R "$GITHUB_REPOSITORY" --workflow image.yml \
    --branch "$branch" --limit 10 --json status,conclusion,headSha -q "
      if any(.[]; .status != \"completed\") then \"busy\"
      elif any(.[]; .headSha == \"$commit\" and .conclusion != \"success\") then \"failed\"
      else \"none\" end" || echo none)
  case "$build" in
    busy) ;;
    failed)
      echo "::error::The build of the image failed"
      exit 1
      ;;
    *)
      looks=$((looks + 1))
      if [ "$looks" -ge 5 ]; then
        echo "::error::There is no image $image, and it is not being built." \
          "Did main and the branch both change what is in it? Then merge main into the branch"
        exit 1
      fi
      ;;
  esac
  echo "Not there yet; build: $build"
  sleep "${WAIT:-60}"
done
echo "There: $image"
