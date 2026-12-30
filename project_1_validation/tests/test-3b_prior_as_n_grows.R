test_that("3b.7: the prior settles down as n grows, for every prior", {
  opened <- study_of("3b_prior_as_n_grows")
  expect_length(opened$arguments, 4)
  withr::local_seed(3)
  for (task in names(opened$arguments)) {
    data <- data_of(opened, task)
    expect_equal(range(data$n), c(30, 100000))
    expect_equal(nrow(data$x), 100000)
    one <- analysis_of(opened, task, data)
    expect_equal(one$measured$n, data$n)
    # at the last step; 1 in 100 is just above it
    expect_lt(tail(one$measured$gap, 1), 1.2 * one$other$chance_gap[1])
  }
  results <- data.frame(
    prior = "flat_r",
    k = 3,
    n = c(30, 30, 100),
    gap = c(0.02, 0.01, 0.005)
  )
  table <- opened$functions$prior_gap_tables(cbind(
    results,
    chance_gap = 0.014
  ))[[1]]
  expect_equal(table$mean_gap, c(0.015, 0.005))
  expect_equal(table$share_below_chance, c(0.5, 1))
})
