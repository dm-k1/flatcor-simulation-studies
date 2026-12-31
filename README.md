# flatcor-simulation-studies: simulation studies of flatcor

Simulation studies of [flatcor](https://github.com/dm-k1/flatcor), an R
package for objective Bayes factors and estimation in linear regression.
A paper with the argument for its priors and their derivations is in
preparation.

> The results in `project_1_validation/results/` are those of the v2 run, made
> by an earlier version of this code (tag
> [`v2-results`](https://github.com/dm-k1/flatcor-simulation-studies/tree/v2-results));
> v1 is at tag
> [`v1-results`](https://github.com/dm-k1/flatcor-simulation-studies/tree/v1-results).
> A first full run was done on 31 December 2026, with looser precision targets
> for several studies. The final results, with the present targets, are still to
> come.

| Project | What it asks |
|---|---|
| [`project_1_validation/`](project_1_validation/) | Do flatcor's four priors work within the Bayesian framework? |

## How it works

- A **study** (`project_*/studies/<study>.R`) is one R file: the function that
  does one dataset from start to finish, how precise the results are, the
  results tables, and at the end what runs. Every row of its design is one kind
  of dataset.
- The **scheduler**, the R package
  [SimScheduler](https://github.com/dm-k1/SimScheduler), runs the tasks on
  several workers until each is precise enough. It knows nothing about the
  studies.

To follow a study, read its steps in words
([`project_1_validation/studies/README.md`](project_1_validation/studies/README.md)),
then its R file.

## Running it

Install the packages with `renv::restore()` and CmdStan with
`cmdstanr::install_cmdstan()`, or use the container image
([`cluster/README.md`](cluster/README.md)). Then:

```bash
Rscript ci/smoke_test.R   # first: a small run of every study, in cache/smoke/
Rscript run.R             # every study
Rscript run.R 1b 3b       # only these
```

- **It can stop at any moment.** Every finished batch is saved
  (`project_*/batches/`), and the same command goes on where it was.
  `project_*/progress/` shows how far each task is.
- **It does not mix versions.** When the code, the condition or a package has
  changed since the saved batches were made, it stops, says what changed, and
  leaves them alone.
- **It has a budget** in core hours (`run.R`). When what it has spent and still
  expects is more, it stops and keeps what is finished.
- **It can be repeated.** Every random number follows from one master seed
  (`run.R`), and any single dataset can be made and fitted again with
  `run_one()`. The same seed gives the same data on every computer, but the fits
  can differ in the last decimals, and Stan's draws with them.

A finished study gets its final table,
`project_*/results/per_dataset/<study>.csv`, with a row per result. The results
tables made from it are saved in `project_*/results/tables/<study>/`, and
`summarise_results()` makes them again. `project_*/results/versions/<study>.txt`
says which versions of R and the packages it was made with. How to use both:
`?run_one` and `?read_results` in SimScheduler. The figures are in a separate
private repository.

## Checks

```bash
Rscript ci/static_check.R                        # seconds: missing functions, wrong order, wrong arguments
Rscript project_1_validation/tests/run_tests.R   # seconds: the studies, without fits
Rscript ci/smoke_test.R                          # 40 minutes or more: everything together, with real fits
```

GitHub runs these on every pull request and `try/` branch, inside the container
image, and checks the format, lintr, the links between these files, the workflow
files and the shell scripts ([`ci.yaml`](.github/workflows/ci.yaml)). The smoke
test only runs when a file that it uses changed, and not only in its comments:
the list is in [`mise.toml`](mise.toml), and `mise run preview` shows the choice
before a push ([mise](https://mise.jdx.dev)). A new file has to be on one of the
two lists there. Nothing runs again after a merge when `main` has exactly the
files that passed. Once a month everything runs, also the links to other
websites, and the image is built anew to see that these versions still install.
The code is formatted with [Air](https://posit-dev.github.io/air/):
`air format .`, or on saving in VS Code. A push that changes the Dockerfile or
`renv.lock` builds a new image first
([`image.yml`](.github/workflows/image.yml)).

## What's where

| Path | What it is |
|---|---|
| `run.R` | Starts a run: which studies, the master seed, the workers and the budget |
| `project_1_validation/` | Project 1: its studies, models, tests, results and docs |
| `ci/` | The smoke test, and helpers for the checks |
| `cluster/` | The container image, and running on a cluster or on AWS |
| `renv.lock` | The pinned packages |
| `air.toml`, `.lintr`, `.vscode/` | How the code is formatted and checked |

## Citation

Cite this repository with the entry in [`CITATION.cff`](CITATION.cff) (GitHub:
"Cite this repository").

## Author

D.M. Kloppenburg, University of Amsterdam.

## Licence

MIT (`LICENSE.md`).

## AI statement

I used Claude (Claude Code) to help write, test and review the code and the
documentation. I checked and tested every change before it was merged.
