# What the validation tests

Every study of the validation in one place: its design, what is tested, what is
expected and why, with what Monte Carlo error and how many datasets, and the
data it uses. It is written before anything is run; the studies report back the
same rows, filled in with the estimate and its distance from the expectation in
Monte Carlo standard errors (MCSE). No row is judged pass or fail. By chance
alone about 4.6% of the estimates lie beyond 2 MCSEs and 0.3% beyond 3.

The validation checks three things for each of the four priors (independent flat
partial r, joint flat partial r, flat R, flat R²), each in two ways:

|   | 1\. Prior sampling | 2\. Posterior estimation | 3\. Bayes factors |
|------------------|------------------|------------------|------------------|
| **a. Computed correctly?** | [1a](#1a-does-the-software-draw-the-prior-it-claims) | [2a](#2a-is-the-posterior-computed-correctly) | [3a](#3a-are-the-bayes-factors-right) |
| **b. Behaves like a default?** | [1b](#1b-is-the-bayes-factor-invariant-to-units-and-coding) | [2b](#2b-how-close-are-the-estimates-to-a-known-truth) | [3b](#3b-do-the-bayes-factors-meet-the-default-prior-criteria) |

Notation: *n* the sample size of one dataset, *k* the number of predictors, *a*
the shape of the prior (*R*² \~ Beta(*a*, 1): *k*/2 for joint flat partial r, ½
for flat R, 1 for flat R²; independent flat partial r has no such shape),
*n*<sub>sim</sub> the number of datasets per cell. Designs are written as
factors crossed: *k* (2, 10) × *n* (50, 200) means the four combinations.

**How many datasets.** The numbers per study, and where each comes from:
[`studies/README.md`](../studies/README.md#how-many-datasets). By the standard
procedure for simulation studies (Burton et al., 2006; Morris et al., 2019),
every quantity gets an accuracy Δ in advance: the smallest deviation from its
expectation that should show. Its Monte Carlo SE must be at most Δ / 1.96, so
that a deviation of Δ reaches the 95% line; equivalently *n*<sub>sim</sub> =
(1.96 σ / Δ)², with σ the SD of the quantity's estimate over datasets. (Burton
et al.'s optional power term is left out: 95%, without power.)

Δ follows the field's conventions. A first full run used different targets, most
of them looser. After its results were seen, they were made equal: 5% for every
size and 10% for growth. The final results will meet these targets; whether they
extend the first run or come from a new one is stated with the results. The
targets:

- **coverage**: a Monte Carlo SE of 1% (Morris et al., 2019, use 0.4–0.5% in
  their examples; 1% is the common upper end), so Δ = .0196;
- **every other quantity with an expected value**: a relative error of 5% of
  that value (the common criteria for relative bias are 5% and 10%), and of 10%
  for the growth of the evidence in 3b: the known rates are for large *n* and
  can be some 6% off at these *n*, and 5% would take four times the computing;
- **a size without an expected value** (1b's changes, 3a's noise): 5% of the
  size itself;
- **something that should hold in every dataset** (3b.1, 3b.2, 3b.7): 59
  datasets. If it holds in all of them, it holds in more than 95% of such
  datasets with 95% confidence, because .95^59 < .05. A log Bayes factor counts
  as 0 when the Bayes factor is at most 10% off (log 1.1 = .095);
- **a direction** ("increases", "positive"): the slope has no expected size, so
  Δ is 10% of the slope itself. The Monte Carlo SE must be at most .051 times
  the slope, or .051 for a slope below 1, because near 0 a share of the slope
  would demand the impossible. A slope of 1 or more is then about 20 Monte Carlo
  SEs from 0. This is the relative fixed-width rule (Glynn & Whitt, 1992; for
  MCMC output, Flegal & Gong, 2015). It asks for the same precision whether a
  slope is positive or negative, so it does not stop on a slope that looks
  clearly positive (which would be optional stopping).

Where σ is known in advance (coverage, from which 2b's starting number follows),
*n*<sub>sim</sub> is computed. Elsewhere it is **measured**, by the classical
sequential fixed-width rule (Chow & Robbins, 1965; shown valid for stochastic
simulations by Glynn & Whitt, 1992, and for MCMC output by Jones et al., 2006):
every cell starts with **50 datasets** (500 in 2a, 475 in 2b, 15 in 3a part B),
fixed in advance, so that its Monte Carlo SE is estimated from enough datasets
(the rule's guard against stopping on a lucky, too small estimate; 50 is our
choice, as an SE is itself uncertain on fewer); when its datasets are done the
SE is estimated again; a cell short of its target gets the datasets it is
estimated to lack, and the cell **stops as soon as its Monte Carlo SE is at most
Δ / 1.96** (the study's `stop_rule` and `target`). Each cell goes its own way:
it is judged on its own results as soon as its own datasets are done, and the
datasets it lacks start at once, without waiting for the other cells
(`?run_simulations` in [SimScheduler](https://github.com/dm-k1/SimScheduler)).
This changes only when work runs, not what the rule decides: a cell's numbers
come from its datasets' names, and its verdict only from its own results. The
rule looks only at the Monte Carlo SE, never at the estimate itself, and it is
fixed before the run: adapting a simulation's size becomes a questionable
practice when it is undisclosed or serves a preferred result (Pawel et al.,
2024). The whole run has a budget of 2,500 core hours. As the run goes, it
estimates what it still has to do: every dataset the rule has asked for and not
yet run, times what a dataset of its task has cost so far. When what it has
spent plus that estimate is more than the budget, the run stops: nothing new
starts, and what is finished is kept. The progress file shows what is left per
task. The researcher then decides, on that cost alone: raise the budget, or
loosen a target (a Δ) and say so, and continue where the run stopped. No study's
results are made from cells that have not reached their target. This is written
down before the run, as the template of Siepe et al. (2024) asks.

**Monte Carlo errors are measured, never taken from a method's own report**
(Koehler et al., 2009; Morris et al., 2019). A quantity averaged over datasets
gets the SD of its estimates over those datasets / √*n*<sub>sim</sub>, which
includes every source of noise, bridge sampling's among them. The error that
bridge sampling reports itself is only shown; 3a part B compares it with the
real spread.

(Each study also has a batch size: how many datasets form one batch, saved as it
finishes. That is bookkeeping for resuming and running in parallel, and changes
no result.)

------------------------------------------------------------------------

## The data sets

Every dataset is made by the study's `generate` function. Its `analyse` function
then does everything with it.

**Randomness.** Every random number follows from one master seed,
`run_simulations(seed = 0)`. From that, the study, the row of its design and the
dataset's number, the scheduler makes one seed for every dataset. R's generator
starts there, so the data follow from it. The analysis starts at a seed of its
own, made from that one and the name of the method. Stan draws outside R, so
each fit gets a seed that is drawn in R (`new_seed()`, `shared/stan.R`) and
saved with the results; bridge sampling starts from the same one.

- **Methods that are compared get the same datasets** (common random numbers;
  Morris et al., 2019), because all methods of a dataset start with the same
  seed, and each makes the data first, without knowing the method (1a, 1b, 2b,
  3b). If one method fails on a dataset, that dataset is left out for all
  methods.
- **Where the data are drawn from the prior itself** (2a, 3a), every prior has
  datasets of its own.

So the same dataset always gives the same numbers, in any order, on any number
of workers and whatever the batch size. The data are the same on every computer,
but the fits can differ in the last decimals, and Stan's draws with them. More
datasets for a task add new ones and leave the earlier ones as they are. Another
master seed repeats the whole validation with fresh numbers.

| Data set | Function | One dataset | Used by | Why this data |
|------------------|------------------|------------------|------------------|------------------|
| **Prior-only predictors** | `exact_predictors()` | *n* = 60 predictors: one; three and eight, each with a sample correlation of exactly 0 or .4 between every pair (no outcome: the model draws the prior) | 1a | one predictor (where joint flat partial r and flat R coincide), a few and many; with correlation, because the prior's direction is defined relative to the predictors' covariance |
| **Ordinary regression** | `data_in_three_versions()` | *n* = 60, three predictors with correlation .4, slopes 0.3, 0.2, 0, noise SD 1 | 1b | the package's own example: realistic, and the same for every prior |
| **Data from the prior** | `data_from_prior()` in `shared/data.R` (3a part B), and through it `truth_and_data()` (2a) and `half_without_x1()` (3a part A) | predictors (correlation .3) × coefficients drawn from the prior being tested + noise; in half the datasets of 3a's part A, *x*₁ = 0 and the others from the prior of the model without *x*₁ | 2a, 3a | SBC and Bayes factor calibration are statements about data drawn from the prior itself |
| **Known slopes** | `known_slopes()` | predictors (correlation ρ) × fixed slopes (*x*₁ = 0.2; the others sparse, one at 0.3, or dense, all 0.1) + noise SD 1 | 2b | estimation is judged against a known truth |
| **Set R²** | `set_r_squared()` | predictors and an outcome built so that the sample *R*² is exactly a given value; in 3b.2 it rises within a dataset, because only the noise gets smaller | 3b.1, 3b.2 | predictive matching and information consistency are statements about given values of *R*² |
| **Nested models** | `growing_data()` | one dataset that grows: every step keeps the people and predictors it had, and adds more. Standard normal predictors for a smaller and a larger model (the larger adds *q* null predictors, or, for the alternative, a real *x*₁ = 0.15), noise SD 1. For 3b.8 and 3b.9 the larger model grows with *n*: *k* = *n*/4 or √*n* predictors (at most 90), with no real slope, or 3 of 0.3 in both models. For 3b.10 it grows the same way, but every predictor is real | 3b.3–3b.6, 3b.8–3b.10 | the rate at which the Bayes factor for the true model grows with *n*, also when the number of predictors grows |

**Data from the prior, in detail.** One dataset = predictors × coefficients +
noise:

| Part | How |
|---|---|
| Predictors | *n* × *k*, normal, correlation .3, centred |
| Noise | standard normal draws, times the noise SD |
| Intercept and noise SD | 2a: drawn from N(0, 10) and lognormal(0, 1), the proper priors the model gets there (σ is a parameter whose rank is checked); 3a: 0 and 1 (the Bayes factor does not depend on them) |
| Which model it comes from | 3a: odd replications from the model without *x*₁, even ones from the model with all *k* |
| Coefficients | **drawn afresh for every dataset from the prior being tested**: *R*² \~ Beta(*a*, 1) and a uniform direction (independent flat partial r: each partial correlation flat on its own, through `draw_coefficients_from_prior()`) |

- **No fixed effect size.** SBC and calibration are statements about data drawn
  from the prior: over all datasets the effect sizes cover everything the prior
  allows, as often as it allows. With one fixed effect size the check would test
  something else (a frequentist property, as in 2b).
- **Predictor correlation .3.** The checks hold for any predictors, since the
  model conditions on them. Correlated rather than independent, because each
  prior's direction is defined relative to the predictors' covariance (the unit
  conversion, factor 3 of the prior), which independent predictors would barely
  exercise; .3 is a modest, realistic value (0 or .5 would serve as well).

------------------------------------------------------------------------

## 1a. Does the software draw the prior it claims?

flatcor's brms model without data (`sample_prior = "only"`) can only draw from
the prior. What is calculated from those draws should follow the distribution
the prior claims. Nothing is estimated here.

**Design:** prior (4) × predictors (one; three and eight, both uncorrelated and
with correlation .4) = 20 settings, *n* = 60. Three and eight predictors both
come with and without correlation, so a problem with either can be told apart. A
row of the design (`studies/1a_prior_sampling.R`) is one set of predictors (5
rows). All four priors are drawn for each, and all quantities come from the same
draws. What each should follow is in `expected_distribution()` in the study.

| Quantity | Settings | Should follow (`distribution`) | Why |
|------------|------------|------------|------------|
| *R*² | all, for joint flat partial r, flat R and flat R²; one predictor for independent flat partial r | `beta`: Beta(*a*, 1), with *a* = *k*/2, ½ and 1; ½ for independent flat partial r | the prior is *R*² \~ Beta(*a*, 1); with one predictor *R*² = *r*² with *r* flat on (−1, 1) |
| *R*² | independent flat partial r with three and eight predictors | `recipe` | its *R*² has no closed form for *k* > 1 |
| each partial correlation | three and eight predictors, for independent and joint flat partial r | `uniform`: U(−1, 1) | each is flat, for every *k* |
| each partial correlation | three and eight predictors, for flat R and flat R² | `share_of_beta`: one predictor's share of an *R*² \~ Beta(*a*, 1) that is divided over *k* predictors without preference | follows exactly from the prior; calculated by a numerical average over *R*². *R*² alone does not show whether the total is divided fairly |

Only that one *R*² needs the **recipe**, the same prior drawn in R, without
Stan: `draw_coefficients_from_prior()`, 200,000 draws.

**Compared:** the KS distance, which is the largest gap between the cumulative
distribution of the draws and the expected one, next to the gap that chance
alone explains (the KS test's .01 critical value for the number of effective
draws, which is that of the quartiles; Vehtari et al., 2021). A row starts with
one run of four chains per prior (10,000 draws) and gets more until, for every
prior and quantity, chance explains at most 1 percentage point (.01). A right
prior still goes above that in 1 of 100 quantities, so about 1 of the 108 here
([`studies/README.md`](../studies/README.md#how-many-datasets)).

Also shown: the number of runs and Stan's divergent transitions. All draws are
kept in the batches, for a figure of both cumulative curves: where a prior is
off (in the middle, in the tails) shows there, not in the gap.

------------------------------------------------------------------------

## 1b. Is the Bayes factor invariant to units and coding?

Bayarri et al. (2012): rescaling, shifting or recoding the predictors and the
outcome leaves the Bayes factor unchanged.

**Design:** prior (4) × change (rescaled: *x*₁ → 100 *x*₁ + 7, *x*₂ → −0.01
*x*₂, *x*₃ → *x*₃ − 50, *y* → 1000 *y* − 3; recoded: *x*₁, *x*₂ → *x*₁ + *x*₂,
*x*₁ − *x*₂) × Bayes factor (whole model against intercept only; *x*₁ with
against without). Data: the ordinary regression data.

*x*₁'s own Bayes factor is not compared after recoding, because *x*₁ is
something else there.

**Compared:** per dataset, the log Bayes factor of the changed version minus
that of the original. The expectation is 0 for every prior and dataset, up to
the noise of the draws and of bridge sampling. Shown per prior, change and Bayes
factor:

**What to know beforehand.** Joint flat partial r, flat R and flat R² depend on
the slopes only through *R*², which is the same in every unit and coding.
Independent flat partial r does not: it is flat on each predictor's own partial
correlation. Other units leave those as they are, but after recoding the
predictors are others, and so is the prior. A calculation without Stan gave
changes of up to about .13 in its log Bayes factor for data like these. So
independent can miss the expectation for the recoded data by more than noise;
that would be a property of the prior, not an error in the software.

| Quantity | Expected | Why |
|------------|------------|------------|
| the mean change over the datasets, with MCSE (SD / √*n*<sub>sim</sub>) | 0 | a change in one direction shows here |
| the size of the changes: their SD and the largest one | as small as the noise; a change of .095 is a Bayes factor 10% off (log 1.1) | changes up and down cancel out in the mean, not here |

**Number of datasets:** measured, from 50, until the MCSE of the SD of the
changes is at most 2.55% of that SD for every prior
([`studies/README.md`](../studies/README.md#how-many-datasets)). For normally
distributed changes that takes about 770 datasets, with some larger ones more.

------------------------------------------------------------------------

## 2a. Is the posterior computed correctly?

Simulation-based calibration (Talts et al., 2018): draw the parameters from the
prior, data from them, fit; if the posterior is right, the rank of each true
value among its posterior draws is uniform.

**Design:** prior (4) × setting (*k* = 8, *n* = 60; *k* = 3, *n* = 50) = 8
cells. Data: data from the prior, intercept and noise SD drawn.

| Quantity, for *R*², *b*₁, σ and the log likelihood | Expected | Why | MCSE | Δ | *n*<sub>sim</sub> |
|------------|------------|------------|------------|------------|------------|
| mean rank, scaled to 0–1 | ½ | evenly spread ranks; estimates that are too high or too low shift them | SD of the ranks / √*n*<sub>sim</sub> | .025: 5% of ½, a shift of about .09 posterior SD | measured, from 500; about 523 if the posterior is right: (.2915 × 1.96 / .025)² |
| SD of the ranks | .2915, that of evenly spread ranks from 0 to 99 | a posterior that is too narrow makes it larger, one that is too wide smaller | the SD of a sample SD of evenly spread ranks | — | the same; its MCSE is then .0056 |

**Why the log likelihood too.** A posterior that ignored the data, and was just
the prior, would give *R*², *b*₁ and σ evenly spread ranks. The log likelihood
depends on the data as well, so its ranks would be far off (Modrák et al.,
2025).

Shown with them: Stan's divergent transitions and the lowest number of effective
draws. 99 of the 1,000 draws are ranked, every tenth, so that they are nearly
independent.

**Why 5% and not 10%:** in a simulation with 1% false alarms, estimates that are
off by .2 posterior SD were noticed 35% of the time with 131 datasets (10%) and
96% of the time with 500.

------------------------------------------------------------------------

## 2b. How close are the estimates to a known truth?

How each prior's posterior estimates behave on data with fixed slopes. The
references are not guaranteed for a Bayesian estimate, so this study describes.

**Design:** *k* (2, 10) × *n* (50, 200) × predictor correlation (0, .7) × other
slopes (sparse, dense) = 16 cells; slope of *x*₁ = 0.2. Methods: the four priors
(Stan), JZS and Zellner–Siow (BayesFactor), OLS. Data: known slopes.

**Main result: the interval score** (Gneiting & Raftery, 2007, eq. 43), one
number for how good the 95% intervals are. For each slope it is the width of the
interval, plus 40 (2 / .05) times the distance by which it misses the true
slope. So an interval scores well when it is narrow and still contains the
truth. It is averaged over **all** slopes, the zero ones too, and divided by the
mean score of OLS on the same datasets: below 1 is better than OLS.

A prior that pulls estimates towards zero scores well on slopes that are zero.
So read the "sparse" cells (one real slope besides *x*₁) apart from the "dense"
ones (all slopes small but real).

| Quantity | Reference | Why | MCSE | Δ | *n*<sub>sim</sub> |
|------------|------------|------------|------------|------------|------------|
| **interval score / OLS's**, all slopes | 1 | below 1 means better than OLS | of a ratio *R* of two means over the same datasets: SD(score − *R* × OLS's score) / √*n*<sub>sim</sub> / OLS's mean score | .05: 5% of OLS's; most methods differ from OLS by only 3–15% | measured, from 475 per cell |
| width of the intervals / OLS's, all slopes | 1 | the first part of the score | the same | — | the same |
| prediction error / OLS's | 1 | below 1 means better than OLS | the same | — | the same |
| coverage of *x*₁'s 95% interval | .95 | nominal | √(*p*(1 − *p*)/*n*<sub>sim</sub>) | — | the same; 475 give an MCSE of 1%: .95 × .05 / .01² |
| bias of *x*₁'s posterior mean, as a share of 0.2 | 0 | OLS is unbiased; a prior that shrinks pulls it below 0 | SD / √*n*<sub>sim</sub> | — | the same |

Only the score decides when there is enough. The others explain it. The final
table has a row per slope (true value, estimate, SD, interval), so they can be
calculated for every slope without fitting again.

------------------------------------------------------------------------

## 3a. Are the Bayes factors right?

**Design:** prior (4) × setting (*k* = 3, *n* = 50; *k* = 8, *n* = 200) = 8
cells; each prior generates its own data and computes its own Bayes factor for
*x*₁. Data: data from the prior, intercept 0 and noise SD 1, half the datasets
from the model without *x*₁.

**Part A: are they right?** Half the datasets come from the model without *x*₁,
and both models are equally likely beforehand.

| Quantity | Expected | Why | MCSE | Δ | *n*<sub>sim</sub> |
|------------|------------|------------|------------|------------|------------|
| **mean probability without *x*₁** (the data-averaged posterior): the mean over the datasets of 1 / (1 + BF₁₀) | ½ | **calibration** (Schad et al., 2023): averaged over data drawn from the prior, the posterior model probabilities return the prior ones | SD over the datasets / √*n*<sub>sim</sub> | .025: 5% of ½ | measured |
| slope of a logistic line of "without *x*₁" on log BF₀₁ | 1 | P(without *x*₁ \| BF₁₀) = 1 / (1 + BF₁₀) for every Bayes factor: below 1 the evidence is too strong, above 1 too weak (the calibration slope of Cox, 1958) | SE of the coefficient | — | the same |

**Both are needed.** Simulated with the Bayes factors of an earlier run, 300
datasets and 1% false alarms: Bayes factors that are all 1.5 times too high were
noticed by the mean 99% of the time and never by the slope. Log Bayes factors
1.5 times too large, so evidence that is too strong in both directions, were
noticed by the mean 7% of the time and by the slope 66%. Evidence that is too
weak (divided by 1.5) is often missed: 10% and 29%.

**Why the mean decides when there is enough.** It uses every dataset in full.
The slope learns only from datasets whose Bayes factor is near 1, because only
there is it uncertain which model made the data; a Δ of .1 for the slope would
take thousands of datasets per cell.

**Part B: how much noise is in them?** The same Bayes factor five times for each
dataset, with fresh posterior draws (as Gronau et al., 2020, recommend).

| Quantity | Expected | Why | MCSE | *n*<sub>sim</sub> |
|------------|------------|------------|------------|------------|
| SD of the repeated log Bayes factors, pooled over the datasets | small: .01 is a Bayes factor 1% off | it describes the noise of the draws and of bridge sampling | from the variances of the datasets, as a share of the SD | measured, until 2.55% of the SD |
| that SD / the reported error | 1 | bridgesampling's approximate error should be the real spread | — | the same |

Shown with them: Stan's divergent transitions and the largest reported error.

------------------------------------------------------------------------

## 3b. Do the Bayes factors meet the default-prior criteria?

The criteria of Bayarri, Berger, Forte and García-Donato (2012); invariance is
[1b](#1b-is-the-bayes-factor-invariant-to-units-and-coding). Where the
expectation is a direction or a limit, the row says so.

**Designs** (every dataset is analysed with all four priors):

- 3b.1: *k* (1, 2, 3) at *n* = *k* + 1 = 3 cells. Data: set R².
- 3b.2: *n* = 20, *k* = 3 = one cell. In every dataset *R*² rises: .9, .99,
  .999, .9999. Data: set R².
- 3b.3–3b.6: setting (3b.3: one null next to two real; 3b.4: *x*₁ real, *q* = 1,
  3, 6; 3b.5: intercept only, *q* = 1, 3, 6; 3b.6: alternative) = 8 cells. In
  every dataset *n* grows from 50 to 5,000 in 4 steps (50, 232, 1,077, 5,000);
  the alternative from 200 in 3 (200, 1,000, 5,000). Data: nested models.
- 3b.7: one cell. 59 samples of three predictors with correlation .5 grow from
  30 to 100,000 people in 4 steps (30, 448, 6,694, 100,000); draws from the
  prior in R, no Bayes factors.
- 3b.8, 3b.9: growth (*k* = *n*/4 at *n* = 50, 97, 186, 360; *k* = √*n* in 6
  steps from *n* = 50 to 2,000) × truth (null; a small model) = 4 cells. Data:
  nested models. All nested models are also analysed with JZS and Zellner–Siow.
- 3b.10: the same two ways to grow = 2 cells. All predictors are real, with
  equal slopes, and together explain *R*² = .2 of the population, however many
  there are. So at every step the outcome is made again, from the same people,
  predictors and noise. Data: nested models.

| Item | Quantity | Expected | Why | MCSE | Δ | *n*<sub>sim</sub> |
|------------|------------|------------|------------|------------|------------|------------|
| 3b.1 | log BF against the intercept-only model at *n* = *k* + 1: mean, lowest and highest | 0, for every prior and dataset | predictive matching: every model fits exactly, the data say nothing | SD over the datasets / √*n*<sub>sim</sub> | — | 59 datasets |
| 3b.2 | log BF as *R*² → 1 in one dataset | rises at every step, in every dataset (a direction); its slope against −log(1 − *R*²) is (*n* − *k* − 3)/2 = 7 for joint, flat R and flat R² | information consistency: a statement about a sequence of datasets of the same size whose evidence goes to infinity | — (shown: bridge sampling's error, about .002 next to log BFs of 13 to 62) | — | 59 datasets |
| 3b.3 | mean slope of the log BF for the truth against log *n*, one per growing dataset | ½ (asymptotic) | model-selection consistency: evidence for a true null grows like *q*/2 log *n* | SD of the slopes / √*n*<sub>sim</sub> | 10% of ½: .05 | measured |
| 3b.4 | the same | *q*/2 (asymptotic) | the same | the same | 10% of *q*/2 | measured |
| 3b.5 | the same, against the intercept-only model | *a* (asymptotic) | the rate against the intercept-only model is the prior's shape | the same | 10% of *a* | measured |
| 3b.6 | mean growth of the log BF for the truth per person, over the last step (1,000 to 5,000 people) | .0109, for every method (asymptotic) | consistency under the alternative | SD of the growth / √*n*<sub>sim</sub> | 10% of the rate | measured |
| 3b.7 | KS distance of the prior with the sample covariance to that with the population covariance | falls below its .01 critical value (a limit) | intrinsic consistency | — | — (a limit) | 59 samples; 53,138 draws from each: chance alone gives at most .01 in 99% of cases, 1.63 × √(2/53,138) (draws only, no Stan fits) |
| 3b.8 | mean slope against log *n*, with more predictors as *n* grows | flat R ¼ and flat R² ½ at *k* = *n*/4, ⅜ and ¾ at *k* = √*n* (asymptotic); positive for the others (a direction) | consistency as *k* grows | the same as 3b.3 | 10% of the rate; for the others 10% of the slope itself | measured |
| 3b.9 | the same, next to three real predictors | positive (a direction) | consistency as *k* grows | the same | as the others in 3b.8 | measured |
| 3b.10 | the same, when all the added predictors are real | positive (a direction) | consistency as *k* grows, with the larger model true | the same | as the others in 3b.8 | measured |

Also shown: Stan's divergent transitions.

**Independent flat partial r in 3b.** It runs 3b.1 to 3b.4 and 3b.6 to 3b.10
with the same tests and rules as the other priors. It has no Beta(*a*, 1) shape,
so 3b.5 needs its own expected rate: *q*/2, the same local shape as joint flat
partial r (near zero its prior is flat on the *q* partial correlations, so its
mass within a small *R* grows like *R*^*q*, as for Beta(*q*/2, 1)). A pre-check
confirmed this value: at *q* = 1, 2, 3, 5 independent's slope lay within one
Monte Carlo SE of *q*/2 and nearly equalled joint's.

**One dataset that grows.** With other datasets at every *n*, only the averages
can be compared. Here every dataset gives a slope of its own, so the results
also show in how many datasets the evidence for the truth grew.

**The expected rates.** They are for large *n*, and the mean slopes are known to
within 10% of them. That the evidence for a true null grows with log *n*, and
the evidence for a real effect with *n* itself, holds for priors that are not 0
at the null in general (Johnson & Rossell, 2010). Where no rate is known, only
the direction is checked and the size is not.

- 3b.2: as *R*² goes to 1, the Bayes factor against the intercept-only model
  grows like (1 − *R*²)^−(*n* − *k* − 3)/2 for every prior with *R*² ~ Beta(*a*,
  1). Independent flat partial r has no such prior, so it should only rise. No
  distance in MCSE is shown: for the other three every dataset says the same.
- 3b.6: a predictor with slope *b* adds log(1 + *b*²)/2 per person, and its
  extra parameter costs log(*n*)/2 in all. From *n*₁ to *n*₂ people that is
  log(1 + *b*²)/2 − log(*n*₂/*n*₁)/(2(*n*₂ − *n*₁)) per person. The prior hardly
  matters.
- 3b.8: without real effects, the data only rule out a population *R*² above
  about √*k*/*n*. A prior with *R*² ~ Beta(*a*, 1) puts about (√*k*/*n*)^*a*
  below that, so the log Bayes factor for the true model grows like *a*
  log(*n*/√*k*): *a*/2 per log *n* at *k* = *n*/4, and 3*a*/4 at *k* = √*n*.
  This needs an *a* that stays the same as *k* grows, so flat R (*a* = ½) and
  flat R² (*a* = 1).

For these *n*, a calculation without Stan gives mean slopes within 1% (*k* =
*n*/4) and 4% (*k* = √*n*) of the rates in 3b.8. In 3b.3 to 3b.5 it is within
about 6% for joint, flat R, flat R² and Zellner–Siow, but JZS is slower to get
there: up to 19% below the rate, in 3b.5 with six predictors. Such a difference
can show, and is then no error in the calculation.

**Why 3b.8 to 3b.10.** They are not in Bayarri et al. (2012) as such, but
stretch their criterion of model-selection consistency to a harder case. That
criterion is about *n* alone, and is usually shown for a fixed number of
predictors. With many predictors, *k* grows with *n*, and then a default prior
can fail. In 3b.8 and 3b.9 the smaller model is the true one, so they show
whether the evidence against useless predictors keeps growing. In 3b.10 the
larger model is true, and its number of real effects grows.

That failure is known for *k* in proportion to *n*, when the larger model is
true but its total effect is small. In regression, the Bayes factor of Zellner
and Siow (1980) then ends up at the model without effects (Moreno et al., 2015;
Wang, 2017). With *n*/*k* = 4 this happens below a population *R*² of about .4,
and 3b.10 has .2. So Zellner–Siow is expected to fail there. The test stays the
same for all six methods: the evidence for the true model should grow. When *k*
grows more slowly than *n*, as with *k* = √*n*, Zellner–Siow is consistent
(Wang, 2017). Berger et al. (2003) found no such failure for the multivariate
Cauchy prior, only for the Smooth Cauchy prior. But they assume a known noise
variance, and mix over priors that get ever narrower, which takes the failure
away (Moreno et al., 2010; Wang, 2017). All of this is about a fixed total *R*²;
when every slope stays the same, *R*² grows with *k*.

**Choices.** *n* from 50 to 5,000 for the rates: a slope against log *n* needs a
wide range. *k* at most 90 for growing *k*: a model has *k* + 3 parameters, and
bridge sampling has been shown to work up to 96 (Gronau et al., 2017). Not
included: whether information consistency starts exactly at *n* = *k* + 3 (it
needs *R*² within 10⁻⁸ of 1, beyond what a sampler resolves).

------------------------------------------------------------------------

## References

- Bayarri, M. J., Berger, J. O., Forte, A., & García-Donato, G. (2012). Criteria
  for Bayesian model choice with application to variable selection. *Annals of
  Statistics*, *40*(3), 1550–1577.
- Berger, J. O., Ghosh, J. K., & Mukhopadhyay, N. (2003). Approximations and
  consistency of Bayes factors as model dimension grows. *Journal of Statistical
  Planning and Inference*, *112*, 241–258.
- Burton, A., Altman, D. G., Royston, P., & Holder, R. L. (2006). The design of
  simulation studies in medical statistics. *Statistics in Medicine*, *25*(24),
  4279–4292.
- Chow, Y. S., & Robbins, H. (1965). On the asymptotic theory of fixed-width
  sequential confidence intervals for the mean. *Annals of Mathematical
  Statistics*, *36*(2), 457–462.
- Cox, D. R. (1958). Two further applications of a model for binary regression.
  *Biometrika*, *45*(3/4), 562–565.
- Flegal, J. M., & Gong, L. (2015). Relative fixed-width stopping rules for
  Markov chain Monte Carlo simulations. *Statistica Sinica*, *25*(2), 655–675.
- Glynn, P. W., & Whitt, W. (1992). The asymptotic validity of sequential
  stopping rules for stochastic simulations. *Annals of Applied Probability*,
  *2*(1), 180–198.
- Gneiting, T., & Raftery, A. E. (2007). Strictly proper scoring rules,
  prediction, and estimation. *Journal of the American Statistical Association*,
  *102*(477), 359–378.
- Gronau, Q. F., et al. (2017). A tutorial on bridge sampling. *Journal of
  Mathematical Psychology*, *81*, 80–97.
- Gronau, Q. F., Singmann, H., & Wagenmakers, E.-J. (2020). bridgesampling: An R
  package for estimating normalizing constants. *Journal of Statistical
  Software*, *92*(10), 1–29.
- Johnson, V. E., & Rossell, D. (2010). On the use of non-local prior densities
  in Bayesian hypothesis tests. *Journal of the Royal Statistical Society:
  Series B*, *72*(2), 143–170.
- Jones, G. L., Haran, M., Caffo, B. S., & Neath, R. (2006). Fixed-width output
  analysis for Markov chain Monte Carlo. *Journal of the American Statistical
  Association*, *101*(476), 1537–1547.
- Koehler, E., Brown, E., & Haneuse, S. J.-P. A. (2009). On the assessment of
  Monte Carlo error in simulation-based statistical analyses. *The American
  Statistician*, *63*(2), 155–162.
- Modrák, M., Moon, A. H., Kim, S., Bürkner, P.-C., Huurre, N., Faltejsková, K.,
  Gelman, A., & Vehtari, A. (2025). Simulation-based calibration checking for
  Bayesian computation: The choice of test quantities shapes sensitivity.
  *Bayesian Analysis*, *20*(2), 461–488.
- Moreno, E., Girón, F. J., & Casella, G. (2010). Consistency of objective Bayes
  factors as the model dimension grows. *Annals of Statistics*, *38*(4),
  1937–1952.
- Moreno, E., Girón, J., & Casella, G. (2015). Posterior model consistency in
  variable selection as the model dimension grows. *Statistical Science*,
  *30*(2), 228–241.
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
  studies to evaluate statistical methods. *Statistics in Medicine*, *38*(11),
  2074–2102.
- Pawel, S., Kook, L., & Reeve, K. (2024). Pitfalls and potentials in simulation
  studies: Questionable research practices in comparative simulation studies
  allow for spurious claims of superiority of any method. *Biometrical Journal*,
  *66*(1), e2200091.
- Schad, D. J., Nicenboim, B., Bürkner, P.-C., Betancourt, M., & Vasishth, S.
  (2023). Workflow techniques for the robust use of Bayes factors.
  *Psychological Methods*, *28*(6), 1404–1426.
- Siepe, B. S., Bartoš, F., Morris, T. P., Boulesteix, A.-L., Heck, D. W., &
  Pawel, S. (2024). Simulation studies for methodological research in
  psychology: A standardized template for planning, preregistration, and
  reporting. *Psychological Methods*. Advance online publication.
- Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A. (2018).
  Validating Bayesian inference algorithms with simulation-based calibration.
  arXiv:1804.06788.
- Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner, P.-C. (2021).
  Rank-normalization, folding, and localization: An improved R̂ for assessing
  convergence of MCMC. *Bayesian Analysis*, *16*(2), 667–718.
- Wang, M. (2017). Mixtures of g-priors for analysis of variance models with a
  diverging number of parameters. *Bayesian Analysis*, *12*(2), 511–532.
- Zellner, A., & Siow, A. (1980). Posterior odds ratios for selected regression
  hypotheses. In J. M. Bernardo, M. H. DeGroot, D. V. Lindley, & A. F. M. Smith
  (Eds.), *Bayesian Statistics* (pp. 585–603). University Press, Valencia.
