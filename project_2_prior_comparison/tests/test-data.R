test_that("every cell's population has the partial correlation and R-squared it is named for", {
  settings <- unique(
    cells_stage1_1a[c("k", "partial_r", "covariates_r_squared", "predictor_correlation")]
  )
  for (i in seq_len(nrow(settings))) {
    cell <- settings[i, ]
    population <- do.call(population_with_partial_r, cell)
    slopes <- population$slopes
    covariance <- population$correlations
    with_y <- drop(covariance %*% slopes)
    everything <- rbind(cbind(covariance, with_y), c(with_y, 1))
    inverse <- unname(solve(everything))
    y <- cell$k + 1
    expect_equal(sum(slopes * with_y) + population$noise_sd^2, 1)
    expect_equal(-inverse[1, y] / sqrt(inverse[1, 1] * inverse[y, y]), cell$partial_r)
    if (cell$k > 1) {
      others <- 2:cell$k
      explained <- sum(with_y[others] * solve(covariance[others, others], with_y[others]))
      expect_equal(explained, cell$covariates_r_squared)
    }
  }
})
