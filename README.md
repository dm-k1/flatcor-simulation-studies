# flatcor-simulation-studies: simulation studies of flatcor

Simulation studies of [flatcor](https://github.com/dm-k1/flatcor), an R
package for objective Bayes factors and estimation in linear regression.
A paper with the argument for its priors and their derivations is in
preparation.

> **`main`.** The validation's results here are those of the full v2 run
> (`project_1_validation/results/`; as first published at tag
> [`v2-results`](https://github.com/dm-k1/flatcor-simulation-studies/tree/v2-results)).
> The earlier v1 results are at tag
> [`v1-results`](https://github.com/dm-k1/flatcor-simulation-studies/tree/v1-results).
> Project 2 has not run yet.


The repository holds an engine, which runs simulation studies on parallel
workers up to their results files, and the projects that use it, each in a
folder of its own:

| Project | What it asks |
|---|---|
| [`project_1_validation/`](project_1_validation/) | Do flatcor's four priors work within the Bayesian framework? |
| [`project_2_prior_comparison/`](project_2_prior_comparison/) | How do the priors' Bayes factors differ in the decisions they lead to? (stage 1 built, not run) |

The engine ([`engine/`](engine/), its README) names no study and no
package; a project tells it everything it needs (`<project>/settings/`).
A new project is a new folder next to the others. Code that every project
needs is in [`shared/`](shared/); `project_x/shared/` is for that project's
studies only.

## Running a project

Restore the environment with `renv::restore()` (it installs flatcor at the
pinned version, with targets, crew and the other packages), or use the
container image of `cluster/Dockerfile`, published by GitHub Actions as
`ghcr.io/dm-k1/flatcor-simulation-studies`. Then, naming the project (a project
folder; it may be left out while there is only one, or set as
`PROJECT=<project>`):

```bash
VALIDATION_SMOKE=1 Rscript run_all.R project_1_validation   # first: a corner of every study, about half an hour
Rscript run_all.R project_1_validation                      # the studies
Rscript run_all.R project_1_validation 3a                   # one study
VALIDATION_FRESH=1 Rscript run_all.R project_1_validation   # the studies, from scratch
VALIDATION_FIRST_ROUND=1 Rscript run_all.R project_1_validation   # the run-time estimate: the first round, then what is left
```

Each project has its own store (`_targets/<project>/`), its own results
(`<project>/results/`) and its own folder in `cache/` for its smoke test,
dry run and recordings, so projects never mix.

A run has a budget in core hours, set per project (`run_budget` in its
`settings/settings.R`; `VALIDATION_BUDGET_CORE_HOURS` overrides it for one
run). It stops, with everything finished kept, when what it has spent plus
what it still expects to cost is more, and logs that estimate every ten
minutes ([`engine/README.md`](engine/README.md), "How a full run goes").

A run ends at the results files, in the project's `results/`: each study's
results (`studies/`) and every dataset's rows (`per_dataset/`). The
smoke test runs every step on a small part of each design, from scratch,
with its results in `cache/` (never mixed with real ones).

### Figures and the notebook: another repository

This repository ends at the results files. The figures and the notebook
that show project 1's results live in
a separate private repository,
which only reads those files; nothing here knows of it.

### Checks while working on the code

From cheapest to most thorough; what each one catches, and the rules the code
keeps to for them, are in [`engine/tests/README.md`](engine/tests/README.md):

```bash
export PROJECT=project_1_validation
Rscript engine/tests/static_check.R                       # seconds: every function called exists, the pipeline is valid
Rscript engine/tests/unit_tests.R                         # seconds: the logic (testthat)
VALIDATION_SMOKE=1 VALIDATION_RECORD=1 Rscript run_all.R  # once: the smoke test, recording its fits
VALIDATION_DRY=1 Rscript run_all.R                        # then, after every change: the dry run, on those fits
```

A stopped run continues where it was. It refuses to
continue with another flatcor than the one it started with (each results
file records the flatcor commit), so one results file never mixes two
versions; start from scratch then. (`targets::tar_make()` runs the pipeline
without that check: for working on a single step.)
[`cluster/README.md`](cluster/README.md) describes the container image, how
long the full run takes, and how to run it on a cluster (Apptainer, a SLURM
job, resubmitting until it is done).

Every push, to any branch, is checked automatically
([`.github/workflows/check.yml`](.github/workflows/check.yml)): lintr, the
links, the workflow files and, for every project folder, inside the published
image, the static check, the unit tests, and the dry run or the smoke test. A
push that changes the environment (the Dockerfile, `renv.lock`) builds and
publishes its image first (`image.yml`).

Real fits run only when something that makes them changed. Every smoke test
keeps what its fits returned, and
[`ci/what_to_test.sh`](ci/what_to_test.sh) looks at what changed since the
last one in the commit's history, on whichever branch it ran:

| Changed | Tested with |
|---|---|
| what fits the models or runs them: `shared/`, `project_X/shared/`, `engine/workers/`, the dry run's own files, `renv.lock`, the Dockerfile | the smoke test, all of the project |
| a study's folder, `project_X/studies/<code>_*/` | the smoke test of that study and of the studies that use its parts ([`ci/smoke_studies.R`](ci/smoke_studies.R)) |
| any other code (`engine/`, `settings/`, `run_all.R`, ...) | the dry run on the recorded fits; the smoke test when a fit it needs was never recorded |
| docs, workflows, unit tests, another project, or only comments ([`ci/changed_code.R`](ci/changed_code.R)) | neither |

**Before a real run**, start every smoke test in full by hand: Actions >
Check > Run workflow, on the commit's branch. By hand here, a project's
studies run alone as `Rscript run_all.R <project> 1b 3b`.

The smoke test is meant to run the way a real run does, because a bug can
hide anywhere the two differ. So it runs in the same image (the same
packages and CmdStan) and with several workers (3, by pretending to have 16
cores), since workers clashing over shared files only happens with more
than one. Two differences remain, on purpose: a cell gets at most one
more batch after its first (later batches run the same code), and it runs a
corner of each design.

## What's where

| Path | What it is |
|---|---|
| `run_all.R` | Runs a project (only the simulation): every study's batches through the scheduler, each cell until it has enough datasets, then the pipeline for the results (`engine/full_run.R`) |
| `_targets.R` | The pipeline: collects the chosen project's steps |
| `engine/` | The engine, with no study or package named in it, meant to carry over to another project unchanged: the scheduler and its workers, the pipeline steps, the results files, the tests and the run-time estimate. Its README explains the words it uses, how a run goes, and what a project and a study provide |
| `project_1_validation/` | Project 1, the validation of flatcor's four priors: its settings, studies, results and docs (its README) |
| `cluster/` | The container image, how long a run takes, and how to run a project on a cluster or AWS |
| `ci/` | Helpers for the checks |
| `.github/workflows/` | The checks on every push (`check.yml`) and the image build (`image.yml`) |
| `renv.lock`, `.lintr` | The pinned packages, shared by the projects; the code style |

## Author

D.M. Kloppenburg, University of Amsterdam.

## License

MIT (`LICENSE.md`).
