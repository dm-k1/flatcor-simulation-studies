## =====================================================================
##  Study 2a: the code
##  What is tested and why: docs/validation_tests.md, study 2a.
##  The design: design.R. _targets.R puts these steps in order.
## =====================================================================


## ---- Simulation-based calibration of one batch -------------------------------------

## One SBC dataset: the true values of the slopes and sigma, drawn from
## the prior (shared/data/from_the_prior.R: the predictors,
## noise, intercept and sigma shared by the priors), and the data for the
## Stan model, as brms makes them
sbc_dataset_2a <- function(setting, replication) {
  data <- data_from_prior(
    setting$prior, setting$k, setting$n,
    x1 = "prior",
    purpose = "sbc",
    replication = replication,
    location_scale = "drawn"
  )
  truth <- list(b = data$coefficients, sigma = data$noise_sd)
  columns <- sprintf("x%d", seq_len(setting$k))
  colnames(data$predictors) <- columns
  stan_data <- stan_parts_of(
    reformulate(columns, response = "y"), data.frame(y = data$outcome, data$predictors),
    setting$prior, proper_priors()
  )$data

  true_values <- posterior::as_draws_rvars(lapply(truth, function(value) {
    posterior::rvar(array(value, dim = c(1, length(value))))
  }))
  SBC::SBC_datasets(
    variables = posterior::as_draws_matrix(true_values),
    generated = list(stan_data)
  )
}

## R-squared for one draw, or for the true values: SBC calls this per draw, with
## plain numbers. `design`: brms's, with the intercept's column
sbc_r_squared_2a <- function(b, sigma, design) {
  predictors <- scale(design[, -1, drop = FALSE], scale = FALSE)
  r_squared_of(matrix(b, nrow = 1), sigma, crossprod(predictors) / nrow(predictors))
}

## Each fit: the posterior from flatcor's Stan model, and the rank of each
## true value among its posterior draws (the SBC package)
sbc_batch_2a <- function(setting, replications, model) {
  future::plan(future::sequential) # the pipeline runs the batches in parallel already

  datasets <- do.call(SBC::bind_datasets, lapply(replications, function(r) {
    sbc_dataset_2a(setting, r)
  }))

  model <- stan_model_of(stan_parts_of(
    y ~ x1, data.frame(y = c(1, 2, 4), x1 = c(1, 3, 2)), setting$prior, proper_priors()
  )$code)

  # SBC seeds each fit from the batch's seed
  seed_name <- name_of("2a", setting$prior, setting$k, replications[1])
  backend <- SBC::SBC_backend_cmdstan_sample(
    model,
    chains = 1,
    iter_warmup = iterations_2a[["warmup"]],
    iter_sampling = iterations_2a[["sampling"]],
    seed = seed_of(seed_name),
    refresh = 0,
    show_messages = FALSE
  )

  result <- SBC::compute_SBC(
    datasets, backend,
    keep_fits = FALSE,
    dquants = SBC::derived_quantities(
      R_squared = sbc_r_squared_2a(b, sigma, X),
      .globals = c("sbc_r_squared_2a", "r_squared_of")
    ),
    thin_ranks = iterations_2a[["sampling"]] / 100
  )

  # every row: its dataset (replication), the seed's name, the machine
  per_fit <- function(table) {
    table <- as.data.frame(table)
    tibble(
      setting,
      replication = replications[table$sim_id],
      id = name_of("2a", setting$prior, setting$k, replications[table$sim_id]),
      batch_seed_name = seed_name,
      machine = machine_of(),
      table
    )
  }
  list(
    # the other slopes were only there for R-squared
    stats = filter(per_fit(result$stats), variable %in% c("R_squared", "b[1]", "sigma")),
    diagnostics = per_fit(merge(
      as.data.frame(result$backend_diagnostics), as.data.frame(result$default_diagnostics),
      by = "sim_id", all = TRUE
    ))
  )
}


## ---- The ranks against a uniform distribution -------------------------------------

## Scaled to 0-1: the mean (expected 1/2), the SD (expected that of a uniform
## rank) and a chi-square over 20 bins (expected 19, its SD under uniformity
## as the MCSE)
rank_summaries_2a <- function(stats) {
  summarise_ranks <- function(rows, keys) {
    scaled <- rows$rank / rows$max_rank[1]
    fits <- length(scaled)
    top <- rows$max_rank[1]
    uniform_sd <- sqrt(((top + 1)^2 - 1) / 12) / top

    bins <- table(cut(scaled, breaks = seq(0, 1, length.out = 21), include.lowest = TRUE))
    chi_square <- sum((bins - fits / 20)^2 / (fits / 20))

    tibble(
      quantity = c("mean scaled rank", "SD of the scaled rank", "chi-square over 20 rank bins"),
      expected = c(0.5, uniform_sd, 19),
      estimate = c(mean(scaled), sd(scaled), chi_square),
      mcse = c(
        uniform_sd / sqrt(fits),
        sqrt((1 / 80 - 1 / 144) / (4 / 12 * fits)),
        sqrt(2 * 19)
      )
    )
  }

  stats |>
    group_by(prior, k, n, variable) |>
    group_modify(summarise_ranks) |>
    ungroup() |>
    mutate(distance_in_mcse = (estimate - expected) / mcse) |>
    with_targets(deltas_2a)
}

## Stan's divergent transitions, per prior and setting
divergences_2a <- function(diagnostics) {
  diagnostics |>
    group_by(prior, k, n) |>
    summarise(
      fits = n(),
      fits_with_divergences = sum(n_divergent > 0),
      divergent_transitions = sum(n_divergent),
      .groups = "drop"
    )
}


## ---- The results file ---------------------------------------------------------

## `stats`, `diagnostics`: the per-fit rows, read from results/per_dataset/
## (study_2a_sbc_fits, study_2a_sbc_diagnostics)
save_results_2a <- function(stats, diagnostics) {
  ranks <- rank_summaries_2a(stats)

  save_study_results_file("2a", list(
    ranks = ranks,
    beyond_reference = beyond_reference(ranks),
    divergences = divergences_2a(diagnostics)
  ))
}
