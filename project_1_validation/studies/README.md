# The six studies, step by step

What each study does, in plain words. For the exact design and the references, see
[`docs/validation_tests.md`](../docs/validation_tests.md); for how many datasets and why,
[`plan/README.md`](../plan/README.md).

| Study | Question |
|---|---|
| [1a](#1a-does-flatcor-draw-the-prior-it-claims) | Does flatcor draw the prior it claims? |
| [1b](#1b-does-the-bayes-factor-stay-the-same-in-other-units) | Does the Bayes factor stay the same in other units? |
| 2a | Is the posterior computed correctly? |
| 2b | How close are the estimates to a known truth? |
| 3a | Are the Bayes factors right? |
| 3b | Do the Bayes factors meet the criteria for default priors? |

Every study file has the same four parts:

| Part | What it does |
|---|---|
| The data | the function that the plan names in `data` makes one dataset |
| One dataset | `analyse()` does everything that is done with one dataset |
| How precise | the function that the plan names in `precision_measure` says whether there is enough |
| The results tables | `summarise_study()` puts all datasets together |

## 1a. Does flatcor draw the prior it claims?

A mistake in the Stan code could give a slightly different prior without any error message. So
we let flatcor draw from the prior alone, without data, and look at what comes out.

1. **Draw from the prior.** The model runs without data, 10,000 draws at a time.
2. **Calculate what the prior makes a claim about:** *R*², or the partial correlation of each
   predictor.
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
3. **Calculate the Bayes factors:** all predictors against none, for all three versions; and with
   *x*₁ against without it, for the original and the rescaled one. After recoding, *x*₁ is
   something else.
4. **Subtract:** the log Bayes factor of the copy minus that of the original.
5. **Repeat for 51 datasets,** and look at the mean change and at the size of the changes. The
   size matters because changes up and down cancel out in a mean.

**It is fine when** the mean change is 0, given its MCSE, and the changes are small: .095 would be a
Bayes factor that is 10% off. They are never exactly 0, because every Bayes factor is an estimate
with some noise.
