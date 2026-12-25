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

The columns before `precision_measure` are the design. From there on they say how much to
run, so changing a rule or a target leaves saved batches valid. Every plan has all columns of
this table, in this order, blank where not used. The design goes between `data` and
`precision_measure`; a study's own targets go after `measured_together`.

| Column | Meaning |
|---|---|
| `data` | The study's function that makes one dataset |
| `precision_measure` | The study's function that measures how precise the results are now, such as `mcse`. `none`: exactly `first` datasets, nothing is measured |
| `precision_target` | How precise is enough: the measure must be at most this |
| `sample_size_rule` | The function that says how many datasets would reach the target, such as `square_root`. Blank where nothing is measured |
| `first`, `batch` | Datasets before the first measurement, and per batch |
| `measured_together` | Tasks with the same text here are measured as one group |

## A study

`studies/<name>.R` belongs to `plan/<name>.csv`. Its functions, in the order they are used:

- the function named in `data`, such as `growing_k(design, dataset)`: makes one dataset
- `analyse(data, design, dataset)`: a data frame with the results of that dataset
- the function named in `precision_measure`, such as `mcse(rows)`: a number per quantity,
  smaller when more precise. For a target that depends on the results: a data frame with
  columns `precision` and `target`
- `summarise_study(rows)`: the results tables, for `summarise_plan()`

`rows` holds the results of all datasets so far, with `dataset`, `task` and the columns
of the plan.

## When is it enough?

Two functions, both named in the plan, are asked in turn when the batches of a group are back:

1. `precision_measure(rows)`: how precise are the results now? If that is at most
   `precision_target`, the group is done.
2. `sample_size_rule(precision, target, datasets)`: if not, how many datasets would reach
   the target?

The scheduler has one rule of its own, `square_root`: `datasets * (precision / target)^2`. An
MCSE is SD / √datasets, so half the MCSE takes four times the datasets. The SD is only an
estimate, so the group is measured again when the new batches are back. For another rule,
write a function in the study's file and put its name in the plan:

```r
one_batch_more <- function(precision, target, datasets) datasets + 1   # rounded up to a batch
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
