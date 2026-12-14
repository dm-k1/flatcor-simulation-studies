# Pre-check: the 3b.5 rate for independent flat partial r

3b.5 tests that the log Bayes factor against the intercept-only model grows like *a* log *n*, with
*a* the prior's Beta(*a*, 1) shape for R². Independent flat partial r has no such shape. The
expected rate *q*/2 comes from an argument: near zero its prior is flat on the *q* partial
correlations, the same local shape as joint flat partial r (Beta(*q*/2, 1)).

This check tested that argument before the full run, so the study tests a value that is known to
be reachable. It is not part of the pipeline (the pipeline loads only `design.R` and `code.R`).

**Setup.** The study's own `rate_bayes_factor_3b()` and `slopes_by_group()`, intercept-only
cells only. *q* = 1, 2, 3, 5; *n* = 50, 200, 1,000, 5,000; 12 datasets per *n* (48 per *q*);
joint flat partial r as control. 44 minutes on 4 cores of a laptop, 28 Nov 2026,
simulation repo at 2c86b62, flatcor 50f0129.

**Result** (`rate_table.csv`):

| prior | *q* | slope | SE | *q*/2 | z |
|---|---|---|---|---|---|
| independent | 1 | 0.451 | 0.058 | 0.5 | −0.84 |
| joint | 1 | 0.451 | 0.055 | 0.5 | −0.89 |
| independent | 2 | 1.011 | 0.117 | 1.0 | 0.10 |
| joint | 2 | 1.001 | 0.111 | 1.0 | 0.01 |
| independent | 3 | 1.561 | 0.115 | 1.5 | 0.53 |
| joint | 3 | 1.554 | 0.110 | 1.5 | 0.49 |
| independent | 5 | 2.365 | 0.173 | 2.5 | −0.78 |
| joint | 5 | 2.323 | 0.164 | 2.5 | −1.08 |

Independent's slope is within one SE of *q*/2 at every *q* and nearly equal to joint's. 3b.5
therefore tests independent against *q*/2 with the same rule as the other priors.

**Rerun** from the repository root (resumes from `cache/prechecks/independent_rate/parts/`):

```
Rscript project_1_validation/studies/3b_default_criteria/prechecks/independent_rate/rate_check.R 12 4
```

The two numbers are datasets per *n* and cores. Local runs need BridgeStan (`BRIDGESTAN` set).
