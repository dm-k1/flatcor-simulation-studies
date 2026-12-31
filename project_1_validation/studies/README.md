# The six studies, step by step

What each study does, in plain words, and [how many datasets it
needs](#how-many-datasets). For the exact design and the references, see
[`docs/validation_tests.md`](../docs/validation_tests.md).

| Study | Question |
|---|---|
| [1a](#1a-does-flatcor-draw-the-prior-it-claims) | Does flatcor draw the prior it claims? |
| [1b](#1b-does-the-bayes-factor-stay-the-same-in-other-units) | Does the Bayes factor stay the same in other units? |
| [2a](#2a-is-the-posterior-computed-correctly) | Is the posterior computed correctly? |
| [2b](#2b-how-close-are-the-estimates-to-a-known-truth) | How close are the estimates to a known truth? |
| [3a](#3a-are-the-bayes-factors-right) | Are the Bayes factors right? |
| [3b](#3b-do-the-bayes-factors-meet-the-criteria-for-default-priors) | Do the Bayes factors meet the criteria for default priors? |

A study is one R file, run by the package
[SimScheduler](https://github.com/dm-k1/SimScheduler). A study with several
kinds of data has a file for each: 3a has two, and 3b has three. Every file has
the same parts:

| Part | What it does |
|---|---|
| The data | the function that `simulation()` gets as `generate` makes one dataset |
| The analysis | the function it gets as `analyse` gets those data, and one method if several are compared |
| How precise | the function it gets as `stop_rule` says how precise the results are. Only where the package's own `mcse_of_means()` will not do |
| The results tables | the function it gets as `summarise` puts all datasets together |
| What runs | the design, and `simulation()` with all of the above and when it is enough |

**A row of the design is one kind of dataset**, and its columns are the
arguments of the functions. A column `label_...` is only for the results tables.
Methods that are compared on the same datasets have no rows of their own:
`methods` in `simulation()` names a list of them, and each runs on its own
worker with the same data. Only where the data are drawn from the prior itself
(2a, 3a), or are about the prior alone (3b.7), does each prior have its own
rows, in the column `prior`. `small` is a small design, for trying the study
out.

For every dataset it goes like this:

```r
data   <- generate(n, k, ...)   # from the dataset's own seed
result <- analyse(data, method)
```

Where methods are compared on the same data (1a, 1b, 2b and 3b), there is a list
with a function per method, in [`shared/methods.R`](../shared/methods.R). Such a
function only makes a model of the data. The analysis takes from it what the
study needs: draws, estimates or a Bayes factor. The methods run on different
workers, and each makes the same data first, from the same seed. A method can be
added to the list later, and then only that one has to run.

The analysis returns `measured` (what must become precise enough) and `other`
(only saved).

**Any fit can be made again.** Its seed is saved with the results: `seed`, or
`seed_a` and `seed_b` for the two models of a Bayes factor. `run_one()` gives
the data and the results of a dataset, and with that seed you also get the
fitted model, on the same computer and with the same versions:

```r
task  <- "growing_data_from_n50_to_n5000_steps4_x10.5_tested1_tested_slope0"
one   <- SimScheduler::run_one("3b_nested_models", task, dataset = 1, method = "flat_r")
study <- SimScheduler::read_study("3b_nested_models")$functions
# the larger model at the first step, with 50 people
fit   <- study$all_models$flat_r(y ~ x1 + x2, one$data$observed[[1]], seed = one$results$seed_b[1])
```

Give it the same settings as the study does, such as `iter` in 2b.

## 1a. Does flatcor draw the prior it claims?

A mistake in the Stan code could give a slightly different prior without any
error message. So we let flatcor draw from the prior alone, without data, and
look at what comes out.

1. **Draw from each of the four priors,** for the same predictors: one, three or
   eight of them, uncorrelated or correlated. The model runs without data,
   10,000 draws at a time.
2. **Calculate what the prior makes a claim about,** from those draws: *R*² and
   the partial correlation of each predictor.
3. **Look up the distribution it should follow.** For *R*² that is known for
   three of the priors. The partial correlations show something *R*² cannot:
   whether the total is divided fairly over the predictors. Their distribution
   is known too. Only *R*² of the independent prior with several predictors has
   no formula; that one is compared with the same prior drawn in another way,
   without Stan.
4. **Find the largest gap** between the two cumulative curves. A gap of .01
   means that they are 1 percentage point apart where they differ most.
5. **Put it next to the gap that chance explains.** Draws from exactly the right
   prior show a gap too. There are enough draws when chance explains at most 1
   percentage point.

**It is fine when** the gaps stay below what chance explains, except for about 1
in 100.

## 1b. Does the Bayes factor stay the same in other units?

Whether height is measured in metres or in centimetres should not change the
evidence.

1. **Make an ordinary dataset:** 60 people and three correlated predictors.
2. **Make two copies that say the same thing differently.** *Rescaled*: other
   units, such as *x*₁ times 100 plus 7. *Recoded*: the sum and the difference
   of *x*₁ and *x*₂ instead of *x*₁ and *x*₂.
3. **Calculate the Bayes factors,** with each of the four priors: all predictors
   against none, for all three versions; and with *x*₁ against without it, for
   the original and the rescaled one. After recoding, *x*₁ is something else.
4. **Subtract:** the log Bayes factor of the copy minus that of the original.
5. **Repeat until the size of the changes is known well enough,** which takes 50
   datasets or more. Then look at the mean change and at the size of the
   changes. The size matters because changes up and down cancel out in a mean.

**It is fine when** the mean change is 0, given its MCSE, and the changes are
small: .095 would be a Bayes factor that is 10% off. They are never exactly 0,
because every Bayes factor is an estimate with some noise. Independent flat
partial r can change a little more after recoding, because it is about each
predictor on its own, and those are others then.

## 2a. Is the posterior computed correctly?

When flatcor combines the prior with data, is the answer right? Nobody knows the
right answer for a given dataset, so we make the truth ourselves
(simulation-based calibration).

1. **Draw a truth from the prior:** slopes, intercept and noise. Make a dataset
   with it.
2. **Let flatcor analyse that dataset.** Of its 1,000 posterior draws we keep
   99, spaced out so that they are nearly independent.
3. **Find the rank of the truth:** how many of the 99 draws are below it? That
   is done for *R*², the slope of *x*₁, the noise SD, and the log likelihood:
   how well the values fit the data. Without that last one, a posterior that
   ignored the data would go unnoticed.
4. **Repeat until the mean rank is known well enough,** which takes about 523
   datasets for each prior and size.
5. **Look at all ranks together.** If the posterior is right, every rank from 0
   to 99 is equally likely. It is like checking a confidence interval, which
   should contain the truth in 95% of datasets, but for all levels at once.

**It is fine when** the mean rank is 0.5 and the SD of the ranks is 0.2915,
given their MCSEs. A mean rank that differs: the estimates are too high or too
low. An SD that is too large: the posterior is too narrow, so too certain. Too
small: it is too wide.

## 2b. How close are the estimates to a known truth?

How good are flatcor's estimates next to those of other methods? This time we
choose the truth ourselves, so we know how far off every estimate is.

1. **Make a dataset with known slopes.** There are 16 kinds of data: 2 or 10
   predictors, 50 or 200 people, correlated or not. The slope of *x*₁ is always
   0.2; the others are mostly zero, or all small.
2. **Analyse the same dataset with six methods:** flatcor's four priors, JZS and
   Zellner–Siow. Each has ordinary least squares (OLS) next to it, on the same
   data.
3. **Write down every slope:** the estimate, its SD and its 95% interval.
4. **Score every interval:** its width, plus 40 times the distance by which it
   misses the true slope. So an interval scores well when it is narrow and still
   contains the truth. The score of a dataset is the mean over all its slopes.
5. **Repeat for at least 475 datasets,** and compare each method's mean score
   with that of OLS. Below 1 is better than OLS.
6. **Explain the score** with the width of the intervals, the prediction error,
   and the bias and coverage of *x*₁.

**There is no pass or fail here.** A prior that pulls estimates towards zero is
biased, but its intervals are narrower. That pays off when most slopes are zero,
and less when they are not.

## 3a. Are the Bayes factors right?

If flatcor says that *x*₁ matters with a probability of 80%, that should be true
in 80% of such cases.

**Part A: are they right?** (`3a_calibration.R`)

1. **Make datasets for which we know the answer.** The odd ones come from a
   model without *x*₁, the even ones from a model with it. The effects are drawn
   from flatcor's own prior.
2. **Calculate the Bayes factor for *x*₁,** and turn it into the probability
   that *x*₁ is not in the model.
3. **Average those probabilities.** Half the datasets are without *x*₁, so the
   mean should be 0.5. Repeat until that mean is known well enough.
4. **Compare the probabilities with the truth, dataset by dataset** (the
   calibration slope). This shows what a mean cannot: evidence that is too
   strong in both directions.

**Part B: how much noise is in them?** (`3a_noise.R`)

5. **Calculate the same Bayes factor five times,** with new draws each time, for
   15 datasets or more.
6. **Compare the real differences** with the error that bridge sampling reports.

**It is fine when** the mean probability is 0.5 and the slope is 1, given their
MCSEs, and the noise is small: an SD of .01 means that a Bayes factor is about
1% off.

## 3b. Do the Bayes factors meet the criteria for default priors?

A default prior should behave sensibly without anybody tuning it. Bayarri and
colleagues (2012) list criteria for that. 1b covers one of them, the units; this
study covers the others.

It has three files, one per kind of data: `3b_fixed_r_squared.R` (3b.1, 3b.2),
`3b_nested_models.R` (3b.3 to 3b.6, 3b.8 to 3b.10) and `3b_prior_as_n_grows.R`
(3b.7).

Every criterion is checked in the same way:

1. **Make data for which we know what should happen.**
2. **Calculate the Bayes factor,** with each of the four priors on the same
   data.
3. **Look whether it happens.** Mostly that is about growth: with more people,
   the evidence for the true model should grow. So we let one dataset grow, from
   50 people to 5,000 for example, and take the log Bayes factor at every step.
   The line through these, against the log of the number of people, has a slope.
   We do that for many datasets. The result is the mean slope, and in how many
   datasets the evidence grew.

| | What should happen | How we see it |
|---|---|---|
| 3b.1 | With only just enough people to fit the model, the data say nothing | the log Bayes factor is 0 |
| 3b.2 | The closer *R*² gets to 1, the stronger the evidence for the predictors | *R*² rises within a dataset, and the log Bayes factor rises at every step; for joint, flat R and flat R² by 7 per unit of −log(1 − *R*²) |
| 3b.3, 3b.4 | If an effect is not there, the evidence against it grows at a known rate | the mean slope is half the number of effects that are tested |
| 3b.5 | The same against the model without any predictors | the mean slope is ½ for flat R, 1 for flat R², and half the number of predictors for the other two |
| 3b.6 | If an effect is there, the evidence for it grows with every person | the mean growth is .0109 per person, for every method |
| 3b.7 | With more people the prior settles down to one fixed shape | 59 samples grow to 100,000 people; at the end, the gap to that shape is no larger than chance explains (by chance alone 1 in 100 is) |
| 3b.8 | The evidence still points to the true model when the number of predictors grows too, and none of them is real | the mean slope is ¼ for flat R and ½ for flat R² when *k* = *n*/4, ⅜ and ¾ when *k* = √*n*, and positive for the others |
| 3b.9 | The same next to three real predictors | the mean slope is positive |
| 3b.10 | The same when all those predictors are real, but small: together they always explain 20% | the mean slope is positive |

3b.8 to 3b.10 are not in that list as such. They stretch one of its criteria,
that the evidence should end up at the true model, to a harder case: a prior
that does this for a fixed number of predictors need not do so when that number
grows too. In 3b.8 and 3b.9 the smaller model is true, in 3b.10 the larger one.

3b.7 is about the prior alone, so it needs no Bayes factors. The nested models
also show JZS and Zellner–Siow, to compare with.

**It is fine when** the slopes with a known rate are at that rate, given their
MCSEs, and the others are positive; of those the size is not checked. The rates
hold for many people; with few they can be a little off.

## How many datasets

There are two ways to have enough:

- **Derived** (`datasets_needed` is a number): the number is known before the
  run, because we know beforehand how much the result varies. Every task gets
  exactly that many.
- **Estimated** (`stop_rule` is `mcse_of_means`, or a function of the study):
  how much the result varies is only known from the results. A task starts with
  `first_datasets` datasets, then it is measured how precise they are, most
  often as a Monte Carlo SE (MCSE), and the task gets more datasets until that
  is at most `target`. With several methods it has to be so for each of them:
  the one that is needs most datasets decides, and all methods get that many.

| Study | Enough when | Kind | Number or target |
|---|---|---|---|
| 1a prior sampling | chance explains a gap of at most 1 percentage point | estimated | chance gap ≤ 0.01, from 1 run of 10,000 draws |
| 1b invariance | the size of the changes is known to 5% | estimated | MCSE of their SD ≤ 2.55% of that SD, from 50 datasets |
| 2a posterior | a mean rank that is 5% off would show | estimated | MCSE ≤ 0.01275, from 500 datasets |
| 2b estimation | the interval score, compared with least squares, is known to 5% | estimated | MCSE ≤ 0.0255, from 475 datasets |
| 3a, part A | an average posterior probability that is 5% off would show | estimated | MCSE ≤ 0.01275, from 50 datasets |
| 3a, part B | the size of the noise is known to 5% | estimated | MCSE ≤ 2.55% of the SD of repeated log Bayes factors, from 15 datasets of 5 runs |
| 3b.1 | if it is 0 in all datasets, it is in more than 95% of such datasets | derived | 59 datasets |
| 3b.2 | if the evidence rises in all datasets, it does in more than 95% of such datasets | derived | 59 datasets |
| 3b.3 to 3b.6, and 3b.8 for flat R and flat R² | a rate that is 10% off would show | estimated | MCSE ≤ 0.051 times the rate, from 50 growing datasets |
| 3b.8 for the other methods, 3b.9, 3b.10 | the slope is known to 10% | estimated | MCSE ≤ 0.051 times the slope, or 0.051 for a slope below 1, from 50 growing datasets |
| 3b.7 | as 1a, for two sets of draws, and as 3b.1 | derived | 59 growing samples of predictors, 53,138 independent draws per set |

### Where a target comes from

For an MCSE we first choose Δ, the smallest deviation that should show. An
estimate lies within 1.96 MCSEs of its true value in 95% of cases, so the MCSE
must be at most **Δ / 1.96**.

Δ is a choice. The two common limits for the bias in simulation studies are 5%
and 10% of the expected value. Where no value is expected, it is a share of the
value that is measured. Here:

- **5% for every size, so the MCSE is at most 0.05 / 1.96 = 0.0255 times the
  value;**
- **10% for how fast the evidence grows (3b.3 to 3b.6 and 3b.8 to 3b.10), so 0.1
  / 1.96 = 0.051 times the value.** The known rates are for large *n*, and at
  these *n* the slopes can be up to about 6% from them, so 5% would be more
  precise than the rates themselves. It would also take four times the datasets,
  in the studies that take the most computing.

The reasons and references:
[`docs/validation_tests.md`](../docs/validation_tests.md), "How many datasets".

An MCSE shrinks with the square root of the number of datasets. So
`datasets * (precision / target)^2` are needed, which SimScheduler's
`needed_for_mcse()` calculates. That is an estimate, so the scheduler measures
again when they are back.

### Does it hold in every dataset?

3b.1, 3b.2 and 3b.7 do not ask how large something is, but whether it holds in
every dataset. If it held in only 95% of them, it would hold in all of *n*
datasets with a probability of 0.95^*n*. That is at most 5% from

    n = log(0.05) / log(0.95) = 58.4, so 59 datasets

So when it holds in all 59, it holds in more than 95% of such datasets, with 95%
confidence.

### How each MCSE is measured

Every study works in the same way: choose the result that answers its question,
decide beforehand how precise it has to be, measure its MCSE, and add datasets
until every method meets the target. An MCSE is always the same thing: how much
the result would vary with other datasets. How to calculate it depends on what
the result is:

| The result is | Used by | MCSE | `stop_rule` |
|---|---|---|---|
| a mean | 2a, 3a part A | SD / √*n* | `mcse_of_means` |
| a mean growth: one number per growing dataset | 3b.3 to 3b.6, 3b.8 to 3b.10 | SD / √*n* of those numbers. A function of its own, only because the target differs between methods | `mcse_of_growth` |
| an SD: how large the changes are | 1b | from the kurtosis, because a few large changes make an SD less certain; as a share of the SD | `mcse_of_sd` |
| an SD within datasets: how large the noise is | 3a part B | SD / √*n* of the datasets' variances, turned into that of an SD; as a share of the SD | `mcse_of_pooled_sd` |
| a ratio of two means: a method against OLS | 2b | SD / √*n* of what the ratio leaves unexplained in each dataset, so noise that both share drops out | `mcse_of_score` |

Not an MCSE: 1a compares a whole curve, so it uses the gap that chance explains
(`chance_gap`). 3b.1, 3b.2 and 3b.7 have a fixed number (`datasets_needed`).

The code of each is in its study, under "How precise"; `mcse_of_means()` is in
SimScheduler.

### Per study

<details>
<summary><b>1a: chance explains at most 1 percentage point</b> (estimated)</summary>

The question is whether draws follow the distribution they should. We look at
the largest gap between the two cumulative curves (the KS distance): .01 means
that they are 1 percentage point apart where they differ most.

Draws from exactly the right prior show a gap too, by chance. With *n*
independent draws it stays below 1.63 / √*n* in 99% of cases (the critical value
of the KS test). We want so many draws that this is at most .01, because then
chance rarely gives a larger gap:

    n = (1.63 / 0.01)^2 = 26,569 draws

- **The 1 percentage point is our choice.** The whole study takes about 15
  core minutes.
- **Stan's draws are related to each other**, so 10,000 of them tell us as much
  as another number of independent ones: the effective draws. That number
  differs along the curve. In a trial, the quartiles had about half of what the
  middle had. The smallest of the three quartiles counts.
- **One quantity is compared with a recipe**: *R*² of independent flat partial r
  with several predictors, which has no formula. The recipe's 200,000 draws add
  some chance of their own: 1.63 × √(1/*n* + 1/200,000). Then .01 takes about
  30,600 effective draws. Everything else is compared with an exact
  distribution.
- **The rule looks only at precision**, never at whether the prior looks right.
  So it cannot stop at a convenient moment.
- **1 in 100 is still above it by chance.** The study looks at 108 quantities,
  so about one gap above its limit is expected when every prior is right.
- **It is an approximation.** The number of effective draws is itself an
  estimate, and it is taken at three points, not along the whole curve.

One run starts, and the function `chance_gap()` says what gap chance explains
now. That gap also halves with four times the draws, so the same
`needed_for_mcse()` estimates the number of runs. The results give every check's
own gap next to what chance explains.
</details>

<details>
<summary><b>1b: the MCSE of the SD of the changes, at most 2.55%</b> (estimated)</summary>

The Bayes factor should not change at all for any dataset, so what counts is the
size of the changes: their SD. The MCSE of an SD, as a share of that SD, is

    sqrt((kurtosis - 1) / (4 n))

- Delta = 5% of the SD, target 0.05 / 1.96 = 0.0255.
- For normally distributed changes the kurtosis is 3, and that takes about 770
  datasets. A few larger changes give a higher kurtosis, and then it takes more.
  So the kurtosis is measured.
- It has to be so for every prior and each kind of change: rescaled or recoded,
  and for *x*₁.

The mean change is far more precise than needed with this many datasets.
</details>

<details>
<summary><b>2a: the MCSE of the mean rank</b> (estimated, but known beforehand)</summary>

If the posterior is right, every rank from 0 to 99 is equally likely. Scaled to
0–1 their mean is 0.5 and their SD 0.2915. We want to know the mean rank to
within delta = 5% of 0.5 = 0.025, so between 0.475 and 0.525. That is a margin
around the middle, not a coverage. The MCSE must then be at most 0.025 / 1.96 =
0.01275.

Because that SD is known, so is the number of datasets:

    n = (0.2915 / 0.01275)^2 = 523

So a fixed number would do. The MCSE is measured from the ranks all the same, to
keep the study like the others. It has to be small enough for each of the three
variables. Their SDs differ a little by chance, so a task stops close to 523,
not exactly there. A task that stops far from it has ranks that are not spread
evenly, which the results table shows too.
</details>

<details>
<summary><b>2b: the MCSE of the interval score, from 475 datasets</b> (estimated)</summary>

The main result is each method's interval score as a share of that of least
squares (OLS). Its MCSE is measured, and the method that is furthest from the
target decides.

- **Target:** delta = 5% of OLS's score, so 0.05 / 1.96 = 0.0255. A delta of 10%
  would hide too much, because most methods differ from OLS by only 3 to 15%.
- **It takes few datasets,** because all methods and OLS get the same ones and
  most of the noise cancels out. In a pilot with 10 predictors the hardest case
  needed about 200.
- **So the starting number is there for the coverage:** an MCSE of 0.01, a
  common convention. For a coverage of .95 that takes .95 × .05 / 0.01² = 475
  datasets. The bias of *x*₁ is then known to about 12% of its slope in the
  hardest case.
</details>

<details>
<summary><b>3a: MCSE at most 0.01275, and 2.55% of the noise</b> (estimated)</summary>

- **Part A:** the average posterior probability of the model without *x*₁ should
  be 1/2. Delta = 5% of that = 0.025, target 0.025 / 1.96 = 0.01275.
- **Part B:** the SD of repeated log Bayes factors. Delta = 5% of that SD,
  target 0.05 / 1.96 = 0.0255. Some datasets give far more noise than others, so
  the MCSE is measured from the variances of the datasets. If all were equally
  noisy it would take about 190 datasets, at five Bayes factors each; in
  practice it takes more.
</details>

<details>
<summary><b>3b.1: 59 datasets</b> (derived)</summary>

With *n* = *k* + 1 every model fits perfectly, so the log Bayes factor should be
0 in every dataset. It counts as 0 when it is at most log(1.1) = 0.095 from it:
a Bayes factor that is at most 10% off, because every fit has some noise. That
10% is our choice. A target of 5% of the expected value is not possible here: 5%
of 0 is 0. So this follows the rule for "does it hold in every dataset?" above.

For joint flat partial r, flat R and flat R² every dataset says the same. For
independent flat partial r it also depends on the predictors, so the table shows
the lowest and highest value next to the mean: when both are at most 0.095 from
0, it holds in every dataset. The expectation is 0 for every prior.
</details>

<details>
<summary><b>3b.2: 59 datasets</b> (derived)</summary>

Every dataset is made with exactly the R² of the design, which rises from .9 to
.9999 while the people and predictors stay the same. The evidence should rise in
each dataset, so there is no mean to be precise about, and the number follows
from the rule for "does it hold in every dataset?" above. For joint flat partial
r, flat R and flat R² the Bayes factor against the intercept depends on the data
only through *n*, *k* and R², so every dataset says the same. For independent
flat partial r it also depends on the predictors, so the datasets show whether
it rises with other predictors too.
</details>

<details>
<summary><b>3b.3 to 3b.6 and 3b.8: 10% of the expected rate</b> (estimated)</summary>

The evidence for the true model should grow at a known rate. Delta is 10% of
that rate, so the target is 0.1 / 1.96 = 0.051 times the rate.
`mcse_of_growth()` multiplies them, because the rate differs between the priors:

| | Expected rate |
|---|---|
| 3b.3, 3b.4 | half the number of tested predictors, per log *n* |
| 3b.5 | 1/2 for flat R, 1 for flat R², half the number of predictors for the others, per log *n* |
| 3b.6 | 0.0109 per person, over the last step |
| 3b.8, *k* = *n*/4 | 1/4 for flat R and 1/2 for flat R², per log *n* |
| 3b.8, *k* = √*n* | 3/8 for flat R and 3/4 for flat R², per log *n* |

Every dataset grows, so each gives one number, and the result is their mean.
3b.8 with *k* = *n*/4 is the most expensive row: it takes about 1,300 growing
datasets, because of flat R.

The rates are for large *n*. At these *n* the mean slope can be up to about 6%
from them, and for JZS up to 19%, without anything being wrong
([`docs/validation_tests.md`](../docs/validation_tests.md), "The expected
rates"). So a difference of that size is no sign of an error.
</details>

<details>
<summary><b>3b.8 to 3b.10: which way does the evidence go?</b> (estimated)</summary>

No rate is known in 3b.9, 3b.10, and in 3b.8 for the methods other than flat R
and flat R². There the slope should be positive, and delta is 10% of the slope
itself: the target is 0.051 times the slope that is measured. For a slope near 0
that would take endless datasets, so for a slope below 1 the target stays 0.051
(`target` in the study).
</details>

<details>
<summary><b>3b.7: 59 samples, 53,138 draws</b> (derived)</summary>

The gap between two sets of draws is compared, as in 1a. These draws are
independent, so their number is known beforehand. Both sets add some chance:
1.63 × √(1/*n* + 1/*n*). For .01 that takes

    n = 2 * (1.63 / 0.01)^2 = 53,138 draws per set

The question is whether the gap ends below that .01 in every growing sample, so
59 samples, by the same rule as 3b.1 and 3b.2. By chance alone 1 in 100 is above
it, so a single one says nothing.
</details>
