# Project 1: the validation. Do flatcor's four priors work?

The validation of [flatcor](https://github.com/dm-k1/flatcor), an R package
for objective Bayes factors and estimation in linear regression: whether each
of its four priors works correctly within the Bayesian framework.
A paper with the argument for the priors and their derivations is in
preparation.

> The results in `results/` are those of the v2 run, made by an earlier version of this code (tag
> [`v2-results`](https://github.com/dm-k1/flatcor-simulation-studies/tree/v2-results));
> v1 is at tag
> [`v1-results`](https://github.com/dm-k1/flatcor-simulation-studies/tree/v1-results).

## The four priors

| | What is flat | Implied $R^2$ | One coefficient's prior |
|---|---|---|---|
| **independent flat partial r** (`prior = "independent_partial_r"`) | each partial correlation, on its own | no closed form for $k > 1$ (Beta(½, 1) for $k = 1$) | a flat partial correlation, for every $k$ |
| **joint flat partial r** (`prior = "joint_partial_r"`) | every valid correlation matrix of $(y, x_1 \ldots x_k)$ | Beta($k/2$, 1), grows with $k$ | a flat partial correlation, for every $k$ |
| **flat R** (`prior = "flat_r"`) | the multiple correlation $R$ | Beta(½, 1), for every $k$ | its share of the flat total; narrows as $k$ grows |
| **flat R²** (`prior = "flat_r_squared"`) | $R^2$ | Beta(1, 1), for every $k$ | its share of the flat total; narrows as $k$ grows |

Project 1 tests all four priors.

The last three are $R^2$ ~ Beta($a$, 1) with $a$ = $k/2$, ½ or 1, and divide the
total over the predictors without preference. As a density on the
coefficients:

```
P(beta) = P(total) x P(this combination | total) x unit conversion
          R^2 ~ Beta(a, 1)     every split equally likely   noise units -> data units
```

flatcor is a plug-in for [brms](https://paulbuerkner.com/brms/): it adds the
prior to brms's Stan model, which draws the prior and gives the posterior. The
Bayes factor between two linear models comes from each model's marginal
likelihood, estimated by bridge sampling. The intercept is flat and σ has
1/σ, not the brms defaults, so that only the slopes' prior differs between the
methods (JZS and Zellner–Siow have the same two built in). All of them get the same tests, without
a favourite. Why these four: the paper, in preparation.

## The validation

What someone needs to trust that each prior works within the Bayesian
framework: three things for every prior, each checked in two ways, with
checks the field already uses.

| | 1. Prior sampling | 2. Posterior estimation | 3. Bayes factors |
|---|---|---|---|
| **a. Computed correctly?** | 1a: the prior draws against the exact prior | 2a: simulation-based calibration | 3a: calibration of the Bayes factor; bridge sampling's error |
| **b. Behaves like a default?** | 1b: invariance | 2b: estimation against a known truth | 3b: the Bayarri et al. (2012) criteria |

Every study reports its estimates against what is expected, with their Monte
Carlo errors; nothing is judged pass or fail per row.

> **TO REFRESH from the full run:** a short summary of the six studies'
> results for each prior (the figures: a separate private repository).

## Reading order

The table of the four priors above is enough to follow the validation. The derivations will be in the
paper's appendix A, which is what "appendix A" means in these documents.

| | Document | What it is |
|---|---|---|
| 1 | [`studies/README.md`](studies/README.md) | **The six studies, step by step**, in plain words |
| 2 | [`plan/README.md`](plan/README.md) | **How many datasets**, and where each number comes from |
| 3 | [`docs/validation_tests.md`](docs/validation_tests.md) | **The exact definitions**: every design, what is expected and why, the data sets and the references |

## Names used

| Name used | Means | Also appears as |
|---|---|---|
| **total** | the explained variance $R^2$ of the whole model (flat R keeps its square root $R$ flat) | "shared total" |
| **shape** $a$ | the first parameter of $R^2 \sim$ Beta($a$, 1): $k/2$, ½ or 1 | `shape` (Stan), `prior_shape()` |
| **share** | the fraction of the total that one predictor gets; Beta(½, (k−1)/2) for every $a$ | $c^2$ (squared alignment, appendix A section 7), $B$ (appendix A section 8) |
| **noise units**, $f$ | an effect divided by the noise SD $\sigma$; $f^2$ is Cohen's $f^2$ | |
| **Bayes factor for a term** | the model with the term against the model without it, each with its own prior | |
| **references** | JZS default (Cauchy, scale 0.354) and Zellner–Siow (scale 1) | |

## Using the priors: what to watch out for

- **Choosing the prior.** Without `prior =`, flatcor uses joint flat partial r. What each prior assumes is in
  [the table of the four priors](#the-four-priors).
- **Shrinkage at small $n$.** With several predictors and a small sample, the
  prior pulls estimates towards zero (study 2b shows how much).
- **Leaving the null model.** Against the intercept-only model, evidence for
  the null grows like $a \log n$: ½ log n for flat R and log n for flat
  R-squared, whatever the number of predictors, and $\tfrac k2 \log n$ for
  joint flat partial r.
- **Under joint flat partial r the claimed $R^2$ grows with $k$.** The median is .63
  with 3 predictors and .87 with 10, so a large model with a modest fit is
  penalised.
- **Flat R-squared with one predictor is not Jeffreys' prior.** Its prior on
  $r$ has density $|r|$, which gives little weight to correlations near zero.
- **Information consistency needs $n \ge k + 3$**, for all four priors.
- **Bayes factors are estimates.** Each comes with a Monte Carlo error
  (bridge sampling's approximate error, which can be optimistic), and models
  up to about 90 predictors stay within the sizes bridge sampling has been
  shown to work for.
- **Scope.** Linear regression with a normal outcome, an intercept and fixed
  effects (continuous predictors, factors tested as one block, interactions,
  polynomials, splines). Not supported: group-level effects, other families,
  distributional models, models without an intercept.

## Running it

From the repository's root (its README, "Running it"):

```bash
Rscript run.R      # every study
Rscript run.R 3a   # one study
```

## What's where

| Path | What it is |
|---|---|
| `plan/` | The tables with what to run, and the R file that makes it: every row is one kind of dataset |
| `studies/` | An R file per plan, read from top to bottom: the data, the analysis, how precise, the results tables |
| `shared/` | What several studies use: the methods that are compared (`methods.R`), fitting with Stan, a Bayes factor from two models, and data from the priors |
| `models/` | The Stan models that brms writes for flatcor's priors, and `compile.R`, which compiles them before a run |
| `tests/` | The studies' tests, without fits |
| `docs/` | The exact definitions |
| `results/` | The v2 run's results, and its record (`RUNS.md`); a new run adds a final table per study in `per_dataset/`, and its results tables in `tables/` |
