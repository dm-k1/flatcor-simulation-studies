#!/bin/sh
## =====================================================================
##  What this commit needs for one project: the smoke test, the dry run or
##  neither (the test job, check.yml)
##
##  Every smoke test in CI keeps what its real fits returned (the artifact
##  recordings-<project>). This script finds the last commit in this
##  commit's history, on any branch, that has them, and looks at what
##  changed since:
##
##    what changed                                      it needs
##    shared/, project_X/shared/, engine/workers/,      smoke, all of project X
##      the dry run's own files, renv.lock, the
##      Dockerfile
##    project_X/studies/<code>_*/                       smoke, that study and what
##                                                      uses it (ci/smoke_studies.R)
##    any other code (engine/, settings/, ci/, ...)     dry: the whole pipeline on the
##                                                      recorded fits
##    docs, .md, .github/, cluster/, the unit tests,    none
##      another project, comments (ci/changed_code.R)
##  Without recordings in the history: smoke, all of the project.
##
##  ci/what_to_test.sh <project>            prints, for $GITHUB_OUTPUT:
##    test=smoke|dry|none   studies=<codes, empty for all>   recordings=<run id>
##  ci/what_to_test.sh <project> <commit>   compare with that commit instead
##  Needs R and the full history, and, unless a commit is given, GH_TOKEN and
##  GITHUB_REPOSITORY (set in Actions).
## =====================================================================
set -e
project=$1
base=$2
run=

if [ -z "$base" ]; then
  found=$(gh api "repos/$GITHUB_REPOSITORY/actions/artifacts?name=recordings-$project&per_page=100" \
    -q '.artifacts | sort_by(.created_at) | reverse | .[] | select(.expired | not)
        | "\(.workflow_run.head_sha) \(.workflow_run.id)"')
  while read -r commit id; do
    if [ -n "$commit" ] && git merge-base --is-ancestor "$commit" HEAD 2>/dev/null; then
      base=$commit
      run=$id
      break
    fi
  done <<EOF
$found
EOF
fi

answer() {
  echo "test=$1"
  echo "studies=$2"
  echo "recordings=$run"
  exit 0
}

if [ -z "$base" ]; then
  echo "$project: no smoke test in this commit's history" >&2
  answer smoke ""
fi
echo "$project: compared with $base, smoke-tested" >&2

# the files whose change can matter to this project; of the .R files, only
# those with changed code
changed=$(
  git diff --name-only --no-renames "$base" HEAD -- . ':!*.R'
  Rscript ci/changed_code.R "$base" . | sed -n "s/^code$(printf '\t')//p"
)

all=
studies=
dry=
while read -r file; do
  case "$file" in
    "") ;;
    # the smoke test
    shared/*.md | "$project"/shared/*.md | "$project"/studies/*.md) ;;
    shared/* | "$project"/shared/* | "$project"/settings/dry_run_seams.R | \
      engine/workers/* | engine/tests/dry_run.R | \
      renv.lock | cluster/Dockerfile | cluster/Dockerfile.dockerignore) all=1 ;;
    "$project"/studies/*/*)
      folder=${file#"$project"/studies/}
      folder=${folder%%/*}
      # a study that is gone: the whole project
      if [ -d "$project/studies/$folder" ]; then
        studies="$studies ${folder%%_*}"
      else
        all=1
      fi
      ;;
    # nothing
    *.md | .github/* | .lintr | .gitignore | cluster/* | engine/tests/unit/* | \
      engine/tests/unit_tests.R | engine/tests/static_check.R | \
      "$project"/docs/* | "$project"/results/* | "$project"/tests/*) ;;
    "$project"/*) dry=1 ;;
    project_*/*) ;;
    # the dry run
    *) dry=1 ;;
  esac
done <<EOF
$changed
EOF

if [ -n "$all" ]; then answer smoke ""; fi
if [ -n "$studies" ]; then
  answer smoke "$(echo "$studies" | tr ' ' '\n' | sed '/^$/d' | sort -u | tr '\n' ' ' | sed 's/ $//')"
fi
if [ -n "$dry" ]; then answer dry ""; fi
answer none ""
