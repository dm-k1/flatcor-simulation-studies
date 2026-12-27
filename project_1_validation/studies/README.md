# The six studies, step by step

What each study does, in plain words. For the exact design and the references, see
[`docs/validation_tests.md`](../docs/validation_tests.md); for how many datasets and why,
[`plan/README.md`](../plan/README.md).

| Study | Question |
|---|---|
| [1a](#1a-does-flatcor-draw-the-prior-it-claims) | Does flatcor draw the prior it claims? |
| [1b](#1b-does-the-bayes-factor-stay-the-same-in-other-units) | Does the Bayes factor stay the same in other units? |
| [2a](#2a-is-the-posterior-computed-correctly) | Is the posterior computed correctly? |
| [2b](#2b-how-close-are-the-estimates-to-a-known-truth) | How close are the estimates to a known truth? |
| [3a](#3a-are-the-bayes-factors-right) | Are the Bayes factors right? |
| [3b](#3b-do-the-bayes-factors-meet-the-criteria-for-default-priors) | Do the Bayes factors meet the criteria for default priors? |

A study with several kinds of data has a file for each: 3a has two, and 3b has three. Every file has the
same parts:

| Part | What it does |
|---|---|
| The data | the function that the plan names in `generate` makes one dataset |
| The analysis | the function in `analyse` gets those data, and one method if several are compared |
| How precise | the function in `target_type` says how precise the results are, and how many datasets they need. Only where the package's own `mcse` will not do |
| The results tables | `summarise_study()` puts all datasets together |

For every dataset it goes like this:

```r
data   <- generate(n, k, ...)   # from the dataset's own seed
result <- analyse(data, method)
```

Where methods are compared on the same data (1a, 1b, 2b and 3b), there is a list with a function per
method, in [`shared/methods.R`](../shared/methods.R). Such a function only makes a model of the data. The
analysis takes from it what the study needs: draws, estimates or a Bayes factor. The methods run on different workers, and each makes the same data first, from the same seed. A method
can be added to the list later, and then only that one has to run.

In 2a and 3a the data are drawn from the prior itself. So there the prior is an argument of both functions, and
every prior has datasets of its own. 3b.7 does the same: it is about the prior alone, without a model.

The analysis returns `measured` (what must become precise enough) and `other` (only saved).

**Any fit can be made again.** Its seed is saved with the results: `seed`, or `seed_a` and `seed_b` for the two
models of a Bayes factor. `run_one()` gives the data and the results of a dataset, and with that seed you also get
the fitted model, on the same computer and with the same versions:

```r
task  <- "growing_data_from_n50_to_n5000_steps4_x10.5_tested1_tested_slope0"
one   <- SimScheduler::run_one("3b_nested_models", task, dataset = 1, method = "flat_r")
study <- SimScheduler::read_study("3b_nested_models")$functions
# the larger model at the first step, with 50 people
fit   <- study$all_models$flat_r(y ~ x1 + x2, one$data$observed[[1]], seed = one$results$seed_b[1])
```

Give it the same settings as the study does, such as `iter` in 2b.

## 1a. Does flatcor draw the prior it claims?

A mistake in the Stan code could give a slightly different prior without any error message. So
we let flatcor draw from the prior alone, without data, and look at what comes out.

1. **Draw from each of the four priors,** for the same predictors: one, three or eight of them,
   uncorrelated or correlated. The model runs without data, 10,000 draws at a time.
2. **Calculate what the prior makes a claim about,** from those draws: *R*² and the partial
   correlation of each predictor.
3. **Look up the distribution it should follow.** For *R*² that is known for three of the
   priors. The partial correlations show something *R*² cannot: whether the total is
   divided fairly over the predictors. Their distribution is known too. Only *R*² of the
   independent prior with several predictors has no formula; that one is compared with the
   same prior drawn in another way, without Stan.
4. **Find the largest gap** between the two cumulative curves. A gap of .01 means that they are
   1 percentage point apart where they differ most.
5. **Put it next to the gap that chance explains.** Draws from exactly the right prior show a gap
   too. There are enough draws when chance explains at most 1 percentage point.

**It is fine when** the gaps stay below what chance explains, except for about 1 in 100.

## 1b. Does the Bayes factor stay the same in other units?

Whether height is measured in metres or in centimetres should not change the evidence.

1. **Make an ordinary dataset:** 60 people and three correlated predictors.
2. **Make two copies that say the same thing differently.** *Rescaled*: other units, such as
   *x*₁ times 100 plus 7. *Recoded*: the sum and the difference of *x*₁ and *x*₂ instead of
   *x*₁ and *x*₂.
3. **Calculate the Bayes factors,** with each of the four priors: all predictors against none, for all three versions; and with
   *x*₁ against without it, for the original and the rescaled one. After recoding, *x*₁ is
   something else.
4. **Subtract:** the log Bayes factor of the copy minus that of the original.
5. **Repeat until the size of the changes is known well enough,** which takes 50 datasets or more. Then look at the mean change and at the size of the changes. The
   size matters because changes up and down cancel out in a mean.

**It is fine when** the mean change is 0, given its MCSE, and the changes are small: .095 would be a
Bayes factor that is 10% off. They are never exactly 0, because every Bayes factor is an estimate
with some noise. Independent flat partial r can change a little more after recoding, because it is about each
predictor on its own, and those are others then.

## 2a. Is the posterior computed correctly?

When flatcor combines the prior with data, is the answer right? Nobody knows the right answer for
a given dataset, so we make the truth ourselves (simulation-based calibration).

1. **Draw a truth from the prior:** slopes, intercept and noise. Make a dataset with it.
2. **Let flatcor analyse that dataset.** Of its 1,000 posterior draws we keep 99, spaced out so
   that they are nearly independent.
3. **Find the rank of the truth:** how many of the 99 draws are below it? That is done for *R*²,
   the slope of *x*₁, the noise SD, and the log likelihood: how well the values fit the data. Without that
   last one, a posterior that ignored the data would go unnoticed.
4. **Repeat until the mean rank is known well enough,** which takes about 523 datasets for each
   prior and size.
5. **Look at all ranks together.** If the posterior is right, every rank from 0 to 99 is equally
   likely. It is like checking a confidence interval, which should contain the truth in 95% of
   datasets, but for all levels at once.

**It is fine when** the mean rank is 0.5 and the SD of the ranks is 0.2915, given their MCSEs. A mean
rank that differs: the estimates are too high or too low. An SD that is too large: the posterior is too
narrow, so too certain. Too small: it is too wide.

## 2b. How close are the estimates to a known truth?

How good are flatcor's estimates next to those of other methods? This time we choose the truth
ourselves, so we know how far off every estimate is.

1. **Make a dataset with known slopes.** There are 16 kinds of data: 2 or 10 predictors, 50 or 200
   people, correlated or not. The slope of *x*₁ is always 0.2; the others are mostly zero, or all
   small.
2. **Analyse the same dataset with six methods:** flatcor's four priors, JZS and Zellner–Siow. Each
   has ordinary least squares (OLS) next to it, on the same data.
3. **Write down every slope:** the estimate, its SD and its 95% interval.
4. **Score every interval:** its width, plus 40 times the distance by which it misses the true
   slope. So an interval scores well when it is narrow and still contains the truth. The score of
   a dataset is the mean over all its slopes.
5. **Repeat for at least 475 datasets,** and compare each method's mean score with that of OLS.
   Below 1 is better than OLS.
6. **Explain the score** with the width of the intervals, the prediction error, and the bias and
   coverage of *x*₁.

**There is no pass or fail here.** A prior that pulls estimates towards zero is biased, but its
intervals are narrower. That pays off when most slopes are zero, and less when they are not.

## 3a. Are the Bayes factors right?

If flatcor says that *x*₁ matters with a probability of 80%, that should be true in 80% of such
cases.

**Part A: are they right?** (`3a_calibration.R`)

1. **Make datasets for which we know the answer.** The odd ones come from a model without *x*₁, the
   even ones from a model with it. The effects are drawn from flatcor's own prior.
2. **Calculate the Bayes factor for *x*₁,** and turn it into the probability that *x*₁ is not in the
   model.
3. **Average those probabilities.** Half the datasets are without *x*₁, so the mean should be 0.5.
   Repeat until that mean is known well enough.
4. **Compare the probabilities with the truth, dataset by dataset** (the calibration slope). This
   shows what a mean cannot: evidence that is too strong in both directions.

**Part B: how much noise is in them?** (`3a_noise.R`)

5. **Calculate the same Bayes factor five times,** with new draws each time, for 15 datasets or
   more.
6. **Compare the real differences** with the error that bridge sampling reports.

**It is fine when** the mean probability is 0.5 and the slope is 1, given their MCSEs, and the noise is
small: an SD of .01 means that a Bayes factor is about 1% off.

## 3b. Do the Bayes factors meet the criteria for default priors?

A default prior should behave sensibly without anybody tuning it. Bayarri and colleagues (2012)
list criteria for that. 1b covers one of them, the units; this study covers the others.

It has three files, one per kind of data: `3b_fixed_r_squared.R` (3b.1, 3b.2),
`3b_nested_models.R` (3b.3 to 3b.6, 3b.8 to 3b.10) and `3b_prior_as_n_grows.R` (3b.7).

Every criterion is checked in the same way:

1. **Make data for which we know what should happen.**
2. **Calculate the Bayes factor,** with each of the four priors on the same data.
3. **Look whether it happens.** Mostly that is about growth: with more people, the evidence for the
   true model should grow. So we let one dataset grow, from 50 people to 5,000 for example, and take the
   log Bayes factor at every step. The line through these, against the log of the number of people, has
   a slope. We do that for many datasets. The result is the mean slope, and in how many
   datasets the evidence grew.

| | What should happen | How we see it |
|---|---|---|
| 3b.1 | With only just enough people to fit the model, the data say nothing | the log Bayes factor is 0 |
| 3b.2 | The closer *R*² gets to 1, the stronger the evidence for the predictors | *R*² rises within a dataset, and the log Bayes factor rises at every step; for joint, flat R and flat R² by 7 per unit of −log(1 − *R*²) |
| 3b.3, 3b.4 | If an effect is not there, the evidence against it grows at a known rate | the mean slope is half the number of effects that are tested |
| 3b.5 | The same against the model without any predictors | the mean slope is ½ for flat R, 1 for flat R², and half the number of predictors for the other two |
| 3b.6 | If an effect is there, the evidence for it grows with every person | the mean growth is .0109 per person, for every method |
| 3b.7 | With more people the prior settles down to one fixed shape | 20 samples grow to 100,000 people; at the end, the gap to that shape is no larger than chance explains (by chance alone 1 in 100 is) |
| 3b.8 | The evidence still points to the true model when the number of predictors grows too, and none of them is real | the mean slope is ¼ for flat R and ½ for flat R² when *k* = *n*/4, ⅜ and ¾ when *k* = √*n*, and positive for the others |
| 3b.9 | The same next to three real predictors | the mean slope is positive |
| 3b.10 | The same when all those predictors are real, but small: together they always explain 20% | the mean slope is positive |

3b.8 to 3b.10 are not in that list as such. They stretch one of its criteria, that the evidence should end up at
the true model, to a harder case: a prior that does this for a fixed number of predictors need not do so when that
number grows too. In 3b.8 and 3b.9 the smaller model is true, in 3b.10 the larger one.

3b.7 is about the prior alone, so it needs no Bayes factors. The nested models also show JZS and
Zellner–Siow, to compare with.

**It is fine when** the slopes with a known rate are at that rate, given their MCSEs, and the others are
positive; of those the size is not checked. The rates hold for many people; with few they can be a little off.
