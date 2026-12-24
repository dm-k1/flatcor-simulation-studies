## =====================================================================
##  Estimates against what was expected of them
## =====================================================================

## Per group of rows: how many lie beyond 2 and 3 MCSEs of their expected
## value, against what chance alone gives
beyond_reference <- function(rows, by = "quantity") {
  groups <- split(rows, rows[by], drop = TRUE)

  per_group <- lapply(names(groups), function(name) {
    distances <- abs(groups[[name]]$distance_in_mcse)
    data.frame(
      group = name,
      estimates = length(distances),
      beyond_2_mcse = sum(distances > 2, na.rm = TRUE),
      expected_by_chance_2 = round(0.0455 * length(distances), 1),
      beyond_3_mcse = sum(distances > 3, na.rm = TRUE),
      expected_by_chance_3 = round(0.0027 * length(distances), 1)
    )
  })

  do.call(rbind, per_group)
}
