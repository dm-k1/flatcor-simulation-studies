# The scheduler

Runs simulation studies batch by batch, on several workers, until every task has
enough datasets. It knows nothing about what a study computes.

| File | What it does |
|---|---|
| `run_plans.R` | `run_plans()`: the queue, when a task has enough, the budget, progress |
| `plan.R` | Reads a plan (CSV) and its study (R file) |
| `batches.R` | Runs one dataset, or a batch of them; saves and reads results |
| `workers.R` | The workers (crew) |

A **task** is one row of a plan, a **batch** some of its datasets, and a **group**
the tasks that are measured together, most often one.

## A plan

The columns before `stop` are the design. `stop` and the columns after it say how much
to run, so changing a target leaves saved batches valid.

| Column | Meaning |
|---|---|
| `data` | The study's function that makes one dataset |
| `stop` | The study's function that measures how precise the results are, such as `mcse`. `count`: exactly `first` datasets, nothing is measured |
| `target` | The largest MCSE that is precise enough |
| `first`, `batch` | Datasets before the first measurement, and per batch |
| `measured_together` | Tasks with the same text here are measured as one group |

## A study

`studies/<name>.R` belongs to `plan/<name>.csv`. Its functions, in the order they are used:

- the function named in `data`, such as `growing_k(design, dataset)`: makes one dataset
- `analyse(data, design, dataset)`: a data frame with the results of that dataset
- the function named in `stop`, such as `mcse(rows)`: the MCSE of each quantity now. For a
  target that depends on the results: a data frame with columns `mcse` and `target`
- `summarise_study(rows)`: the results tables, for `summarise_plan()`

`rows` holds the results of all datasets so far, with `dataset`, `task` and the columns
of the plan.

## When is it enough?

A batch comes back, the study's function says how precise the results are now, and
`datasets_needed(mcse, target, datasets)` how many datasets would reach the target. The
default is `datasets * (mcse / target)^2`: an MCSE is SD / √datasets, so half the MCSE
takes four times the datasets. The SD is only an estimate, so the group is measured again
when the new batches are back. For another rule, give `run_plans()` your own function:

```r
run_plans(..., datasets_needed = function(mcse, target, datasets) datasets + 10)
```

## Looking at results

When all tasks of a study are done, `results/per_dataset/<name>.csv` is its final table:
one row per result, with its scores, `task`, `dataset` and design. Any of those datasets
can be made and fitted again, with the same data and the same numbers:

```r
one <- run_one("1b_invariance", "ordinary_regression_flat_r_k3_n60", 7)   # dataset 7
one$data                                                     # the data
one$rows                                                     # its results

read_results("1b_invariance")      # every result so far, with each fit's own tables
summarise_plan("1b_invariance")    # the results tables
read_batch("1b_invariance", "ordinary_regression_flat_r_k3_n60", 2)      # one saved batch
rerun_batch("1b_invariance", "ordinary_regression_flat_r_k3_n60", 2)     # the same, again
```

`progress/<name>.csv` shows how far each task is.

## Seeds

`run_plans(seed = 0)` is the master seed; every other seed is made from it.

- The scheduler starts R's generator for every dataset with a seed made from the master
  seed, the study, the task and the dataset's number. So the batch size, the order and the
  number of workers do not change the results.
- A study that sets seeds itself (for data that several tasks share, for Stan) makes them
  from `master_seed`, which it gets from the scheduler.

Another master seed repeats the whole simulation with fresh random numbers. Batches hold
theirs, and a run refuses to add to batches of another one: move the study's folder in
`batches/` first.

## When the code changes

Before anything runs, `cached` compares the code, design and package versions with those
the saved batches were made with. If they differ the run stops, says what changed, and
leaves the batches alone.

## Tests

```bash
Rscript scheduler/tests/run_tests.R
```
