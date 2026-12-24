#!/bin/sh
## =====================================================================
##  Runs what ci/what_to_test.sh asks for, for one project, in the
##  published image (the test job, check.yml)
##
##  ci/run_tests.sh <project> smoke|dry|none [studies]
##
##  smoke   a smoke test that also records its fits. The recordings of an
##          earlier one (cache/<project>/dry_recordings/, put there by the
##          job) stay for the studies not run now.
##  dry     the dry run on those recordings. When the design changed so much
##          that a fit of that shape was never recorded, the smoke test after
##          all.
##  Afterwards the file cache/smoke_tested is there when a smoke test ran.
## =====================================================================
set -e
project=$1
test=$2
studies=$3
image="${IMAGE:?}:$(cluster/image_tag.sh)"
recordings="cache/$project/dry_recordings"
mkdir -p cache

in_image() { docker run --rm -v "$PWD":/project "$@" < /dev/null; }
# the image makes its files as root: this user's, so they can be moved here
own_files() { sudo chown -R "$(id -u):$(id -g)" cache; }
own_files

smoke() {
  if [ -n "$studies" ]; then
    # shellcheck disable=SC2086   # one word per study
    studies=$(in_image "$image" Rscript ci/smoke_studies.R "$project" $studies | tail -n 1)
  fi
  echo "Smoke test of $project: ${studies:-every study}"
  rm -rf cache/earlier_recordings
  if [ -d "$recordings" ]; then mv "$recordings" cache/earlier_recordings; fi
  # 16 cores pretended, so 3 workers, as a real run has several: clashes
  # between workers only show then
  # shellcheck disable=SC2086
  in_image -e VALIDATION_SMOKE=1 -e VALIDATION_RECORD=1 \
    -e R_PARALLELLY_AVAILABLECORES_SYSTEM=16 \
    "$image" Rscript run_all.R "$project" $studies
  own_files
  # the new recordings first, the earlier ones where there is no new one
  if [ -d cache/earlier_recordings ]; then
    (cd cache/earlier_recordings && find . -type f) | while read -r file; do
      if [ ! -e "$recordings/$file" ]; then
        mkdir -p "$recordings/$(dirname "$file")"
        mv "cache/earlier_recordings/$file" "$recordings/$file"
      fi
    done
  fi
  touch cache/smoke_tested
}

case "$test" in
  none) echo "Nothing the pipeline of $project runs has changed" ;;
  smoke) smoke ;;
  dry)
    log=cache/dry_run.log
    if in_image -e VALIDATION_DRY=1 "$image" Rscript run_all.R "$project" > "$log" 2>&1; then
      cat "$log"
    else
      cat "$log"
      grep -q "Dry run: no recording of" "$log" || exit 1
      echo "The design has fits that were never recorded: the smoke test instead"
      own_files
      studies=
      smoke
    fi
    ;;
  *) echo "Unknown test: $test" >&2; exit 1 ;;
esac
