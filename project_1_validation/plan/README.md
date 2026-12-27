# The plans, and when each study has enough

What each study does, step by step: [`studies/README.md`](../studies/README.md).

Every study has its plan here as a CSV. The R file with the same name makes it, so change that one
and run it again:

```bash
Rscript project_1_validation/plan/3b_nested_models.R
```

**A row is one kind of dataset.** Methods that are compared on the same datasets have no rows
of their own: the column `methods` names a list of them, and each runs on its own worker with the
same data. The lists are in [`shared/methods.R`](../shared/methods.R): flatcor's four
priors, or those and the two defaults. Only where the data are drawn from the
prior itself (2a, 3a), or are about the prior alone (3b.7), does each prior have its own rows, in the column
`arg_prior`.

The beginning of a column's name says who uses it. More about them: `?plans` in the package
[SimScheduler](https://github.com/dm-k1/SimScheduler), which runs the plans.

| Columns | |
|---|---|
| `generate` | the study's function that makes the data |
| `analyse` | the study's function that analyses them, with one method |
| `arg_...` | their arguments: `arg_n` (people) is passed as `n`, `arg_k` (predictors) as `k` |
| `methods` | the methods to compare on the same datasets: the name of a list with a function for each |
| `target_type`, `target` | when it is enough |
| `first`, `batch` | datasets before the first measurement, and per batch |
| `label_...` | only for the results tables |

True slopes have a column each: `arg_x1`, `arg_x2`, `arg_x3`. A blank one means that the predictor is not there.
Two plans have too many predictors for that:

- **2b:** `arg_others` is the slope of every predictor after *x*₂. `label_slopes` is "sparse" (one real slope next to
  *x*₁) or "dense" (all are real, and small).
- **3b, nested models:** `arg_x1` to `arg_x3` are in both models. Only the larger model has the `arg_tested` other
  predictors, each with the true slope `arg_tested_slope`. Every dataset grows (also in 3b.7) from `arg_from_n` to `arg_to_n` people
  in `arg_steps` steps, evenly spread over log *n*. With `arg_k_grows` ("n/4" or "sqrt(n)") the larger model gets more
  predictors at every step too. With `arg_total_r_squared` the tested predictors
  are all real and together explain that share, however many there are.

There are two ways to have enough:

- **Derived** (`target_type` is `count`, and `target` that number): the number is known before the run, because we know
  beforehand how much the result varies. Every task gets exactly that many.
- **Estimated** (`target_type` is `mcse`, or a function of the study): how much the result varies is only known from the
  results. A task starts with `first` datasets, then it is measured how precise they are,
  most often as a Monte Carlo SE (MCSE), and the task gets more datasets until that is at
  most `target`. With several methods it has to be so for each of them: the one that is
  needs most datasets decides, and all methods get that many. The function that measures also says how many are
  needed.

| Study | Enough when | Kind | Number or target |
|---|---|---|---|
| 1a prior sampling | chance explains a gap of at most 1 percentage point | estimated | chance gap ≤ 0.01, from 1 run of 10,000 draws |
| 1b invariance | the size of the changes is known well enough | estimated | MCSE of their SD ≤ 10% of that SD, from 50 datasets |
| 2a posterior | a mean rank that is 5% off would show | estimated | MCSE ≤ 0.01275, from 500 datasets |
| 2b estimation | the interval score, compared with least squares, is known to 5% | estimated | MCSE ≤ 0.0255, from 475 datasets |
| 3a, part A | an average posterior probability that is 10% off would show | estimated | MCSE ≤ 0.0255, from 50 datasets |
| 3a, part B | the size of the noise is roughly known | estimated | MCSE ≤ 20% of the SD of repeated log Bayes factors, from 15 datasets of 5 runs |
| 3b.1 | the log Bayes factor of 20 datasets, and their spread | our choice | 20 datasets |
| 3b.2 | in all 20 datasets the evidence is followed as R² rises | our choice | 20 datasets |
| 3b.3 to 3b.6, and 3b.8 for flat R and flat R² | a rate that is 10% off would show | estimated | MCSE ≤ 0.051 times the rate, from 50 growing datasets |
| 3b.8 for the other methods, 3b.9, 3b.10 | the sign of the slope is clear | estimated | MCSE ≤ 10% of the slope, or 0.051, from 50 growing datasets |
| 3b.7 | as 1a, for two sets of draws | derived; 20 is our choice | 20 growing samples of predictors, 26,569 independent draws each |

## Where a target comes from

For an MCSE we first choose Δ, the smallest deviation that should show. An estimate lies within 1.96
MCSEs of its true value in 95% of cases, so the MCSE must be at most **Δ / 1.96**.

Δ is a choice. Here it is 10% of the expected value, a common limit for the bias in
simulation studies, at the loose end (5% is the stricter one). 2a and 2b
use the 5%, for the reasons below. The reasons and references:
[`docs/validation_tests.md`](../docs/validation_tests.md), "How many datasets".

An MCSE shrinks with the square root of the number of datasets. So
`datasets * (precision / target)^2` are needed, which SimScheduler's `datasets_needed()` calculates. That is an
estimate, so the scheduler measures again when they are back.

## How each MCSE is measured

Every study works in the same way: choose the result that answers its question, decide beforehand how
precise it has to be, measure its MCSE, and add datasets until every method meets the target. An MCSE is
always the same thing: how much the result would vary with other datasets. How to calculate it depends on what the result is:

| The result is | Used by | MCSE | `target_type` |
|---|---|---|---|
| a mean | 2a, 3a part A | SD / √*n* | `mcse` |
| a mean growth: one number per growing dataset | 3b.3 to 3b.6, 3b.8 to 3b.10 | SD / √*n* of those numbers. A function of its own, only because the target differs between methods | `mcse_of_growth` |
| an SD: how large the changes are | 1b | from the kurtosis, because a few large changes make an SD less certain; as a share of the SD | `mcse_of_sd` |
| an SD within datasets: how large the noise is | 3a part B | SD / √*n* of the datasets' variances, turned into that of an SD; as a share of the SD | `mcse_of_spread` |
| a ratio of two means: a method against OLS | 2b | SD / √*n* of what the ratio leaves unexplained in each dataset, so noise that both share drops out | `mcse_of_score` |

Not an MCSE: 1a compares a whole curve, so it uses the gap that chance explains (`chance_gap`). 3b.1, 3b.2 and 3b.7
have a fixed number (`count`).

The code of each is in its study, under "How precise"; `mcse` is in SimScheduler.

## Per study

<details>
<summary><b>1a: chance explains at most 1 percentage point</b> (estimated)</summary>

The question is whether draws follow the distribution they should. We look at the largest gap
between the two cumulative curves (the KS distance): .01 means that they are 1 percentage
point apart where they differ most.

Draws from exactly the right prior show a gap too, by chance. With *n* independent draws
it stays below 1.63 / √*n* in 99% of cases (the critical value of the KS test). We want so many
draws that this is at most .01, because then chance rarely gives a larger gap:

    n = (1.63 / 0.01)^2 = 26,569 draws

- **The 1 percentage point is our choice.** The whole study takes about 15
  core minutes.
- **Stan's draws are related to each other**, so 10,000 of them tell us as much as another number
  of independent ones: the effective draws. That number differs along the curve. In a trial,
  the quartiles had about half of what the middle had. The smallest of the three quartiles
  counts.
- **One quantity is compared with a recipe**: *R*² of independent flat partial r with several
  predictors, which has no formula. The recipe's 200,000 draws add some chance of their own:
  1.63 × √(1/*n* + 1/200,000). Then .01 takes about 30,600 effective draws. Everything else is
  compared with an exact distribution.
- **The rule looks only at precision**, never at whether the prior looks right. So it cannot
  stop at a convenient moment.
- **1 in 100 is still above it by chance.** The study looks at 108 quantities, so about one
  gap above its limit is expected when every prior is right.
- **It is an approximation.** The number of effective draws is itself an estimate, and it is
  taken at three points, not along the whole curve.

One run starts, and the function `chance_gap()` says what gap chance explains now. That gap also
halves with four times the draws, so the same `datasets_needed()` estimates the number of
runs. The results give every check's own gap next to what chance explains.
</details>

<details>
<summary><b>1b: the MCSE of the SD of the changes, at most 10%</b> (estimated)</summary>

The Bayes factor should not change at all for any dataset, so what counts is the size of the
changes: their SD. The MCSE of an SD, as a share of that SD, is

    sqrt((kurtosis - 1) / (4 n))

- For normally distributed changes the kurtosis is 3, and 10% takes 50 datasets. A few larger
  changes give a higher kurtosis, and then it takes more. So the kurtosis is measured. In the
  data of an earlier full run, 50 datasets gave 8% to 13.5%; the last one would need about 90.
- It has to be at most 10% for every prior and each kind of change: rescaled or recoded, and for *x*₁.
- **Here the MCSE itself is 10%, not 10% / 1.96**, so the 95% margin is about 20% of the SD. The question
  is only how large the changes are, roughly, next to a change that would matter. The stricter
  target would take about 200 datasets or more, and these fits are slow.

The mean change is far more precise than needed with this many datasets.
</details>

<details>
<summary><b>2a: the MCSE of the mean rank</b> (estimated, but known beforehand)</summary>

If the posterior is right, every rank from 0 to 99 is equally likely. Scaled to 0–1 their mean is
0.5 and their SD 0.2915. We want to know the mean rank to within delta = 5% of 0.5 = 0.025, so
between 0.475 and 0.525. That is a margin around the middle, not a coverage. It is 5% and not the
10% of the other studies because these fits take only a second. The MCSE must then
be at most 0.025 / 1.96 = 0.01275.

Because that SD is known, so is the number of datasets:

    n = (0.2915 / 0.01275)^2 = 523

So a fixed number would do. The MCSE is measured from the ranks all the same, to keep the study
like the others. It has to be small enough for each of the three variables. Their SDs differ a
little by chance, so a task stops close to 523, not exactly there. A task that stops far from it has
ranks that are not spread evenly, which the results table shows too.
</details>

<details>
<summary><b>2b: the MCSE of the interval score, from 475 datasets</b> (estimated)</summary>

The main result is each method's interval score as a share of that of least squares (OLS). Its
MCSE is measured, and the method that is furthest from the target decides.

- **Target:** delta = 5% of OLS's score, so 0.05 / 1.96 = 0.0255. The 10% of the other studies would hide
  too much, because most methods differ from OLS by only 3 to 15%.
- **It takes few datasets,** because all methods and OLS get the same ones and most of the noise
  cancels out. In a pilot with 10 predictors the hardest case needed about 200.
- **So the starting number is there for the coverage:** an MCSE of 0.01, a common convention.
  For a coverage of .95 that takes .95 × .05 / 0.01² = 475 datasets. The bias of *x*₁ is then known to
  about 12% of its slope in the hardest case.
</details>

<details>
<summary><b>3a: MCSE at most 0.0255, and 20% of the noise</b> (estimated)</summary>

- **Part A:** the average posterior probability of the model without *x*₁ should be 1/2.
  Delta = 10% of that = 0.05, target 0.05 / 1.96 = 0.0255.
- **Part B:** the SD of repeated log Bayes factors, with an MCSE of at most 20% of that SD. So the 95%
  margin is about 40%. That is wide, but the question is only how large the noise is, roughly: in an
  earlier run it was about 1% of the Bayes factor, and 1.4% would change nothing.
  Some datasets give far more noise than others, so the MCSE is measured from the variances of the
  datasets. In that run 20% would have taken 4 to 25 datasets per row; 10% up to 100, at
  five Bayes factors each.
</details>

<details>
<summary><b>3b.1: 20 datasets</b> (our choice)</summary>

With *n* = *k* + 1 every model fits perfectly, so the log Bayes factor should be 0. For joint flat partial r, flat R
and flat R² every dataset says the same. For independent flat partial r it also depends on the predictors, so the
table shows the lowest and highest value next to the mean. The expectation is 0 for every prior.
</details>

<details>
<summary><b>3b.2: 20 datasets</b> (our choice)</summary>

Every dataset is made with exactly the R² of the plan, which rises from .9 to .9999 while the people and
predictors stay the same. The evidence should rise in each dataset, so there is no mean to be precise about.
For joint flat partial r, flat R and flat R² the Bayes factor against the intercept depends on the data only
through *n*, *k* and R², so every dataset says the same. For independent flat partial r it also depends on the
predictors: 20 datasets, our choice, show whether it rises with other predictors too.
</details>

<details>
<summary><b>3b.3 to 3b.6 and 3b.8: a tenth of the expected rate</b> (estimated)</summary>

The evidence for the true model should grow at a known rate. Delta is 10% of that rate, so the target is
0.1 / 1.96 = 0.051 times the rate. `mcse_of_growth()` multiplies them, because the rate differs between the priors:

| | Expected rate |
|---|---|
| 3b.3, 3b.4 | half the number of tested predictors, per log *n* |
| 3b.5 | 1/2 for flat R, 1 for flat R², half the number of predictors for the others, per log *n* |
| 3b.6 | 0.0109 per person, over the last step |
| 3b.8, *k* = *n*/4 | 1/4 for flat R and 1/2 for flat R², per log *n* |
| 3b.8, *k* = √*n* | 3/8 for flat R and 3/4 for flat R², per log *n* |

Every dataset grows, so each gives one number, and the result is their mean. 3b.8 with *k* = *n*/4 is the most
expensive row: a simulation without Stan says about 1,400 growing datasets, because of flat R.
</details>

<details>
<summary><b>3b.8 to 3b.10: is the slope positive?</b> (estimated)</summary>

Where no rate is known only the direction is checked, not the size: in 3b.9, 3b.10, and in 3b.8 for the methods other
than flat R and flat R². So the MCSE itself may be 10% of the slope, which puts the slope ten MCSEs from 0. For a slope
near 0 that would take endless datasets, so the target is never smaller than 0.051 (`target` in the plan).
In 3b.10 with *k* = *n*/4, JZS needs about 300 growing datasets.
</details>
