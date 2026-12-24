# shared: code for every project

What more than one project needs. The engine loads this folder before the
project's own code. What only one project's studies share goes in that
project's own `shared/` (`project_x/shared/`).

| File | What it is |
|---|---|
| `flatcor_models.R` | Every fit with flatcor's brms plug-in: the priors on the intercept and sigma, one fit, its marginal likelihood, and building the models once |
| `compared_methods.R` | The methods compared, and the log Bayes factor between two models under each: the one function every study calls (`log_bayes_factor_between()`) |
| `standalone-bayes-factor.R` | The Bayes factor of two brms fits, with BridgeStan's log density. An unedited copy from [dmk](https://github.com/dm-k1/dmk), so change it there and copy it again. Its own licence: GPL-2, as brms |
