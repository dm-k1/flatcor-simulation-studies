test_that("text stays text, numbers are doubles, and blank cells are left out of the design", {
  file <- write_plan(
    project_of(fake_project()),
    paste(
      "part,truth,n,q,precision_measure,first,batch,precision_target",
      "a b,true,100000,,none,2,1,0.1",
      "c,true,50,0.5,none,2,1,",
      sep = "\n"
    )
  )
  plan <- read_plan(file)
  expect_identical(plan$truth, c("true", "true"))
  expect_identical(
    design_of(plan, 1),
    list(data = "number", part = "a b", truth = "true", n = 100000)
  )
  expect_identical(plan$task, c("number_a-b_true_n100000", "number_c_true_n50_q0.5"))
})

test_that("a blank column fits with the numbers another plan has there", {
  blank <- read_plan(fake_project("n,x,precision_measure,first,batch\n1,,none,1,1"))
  filled <- read_plan(fake_project("n,x,precision_measure,first,batch\n1,2,none,1,1"))
  expect_identical(dplyr::bind_rows(blank, filled)$x, c(NA, 2))
})

test_that("a plan with a mistake is refused", {
  refused <- function(plan, why, ...) expect_error(open_study(fake_project(plan, ...)), why)
  start <- "n,precision_measure,first,batch\n"
  refused(paste0("name,", substring(start, 3), "a,none,1,1\nA,none,1,1"), "same design")
  refused(paste0(start, "1,,1,1"), "blank")
  refused(paste0(start, "1,none,1.5,1"), "whole numbers")
  refused(paste0(start, "1,mcsse,1,1"), "needs a function mcsse")
  refused(paste0("data,", start, "numbr,1,none,1,1"), "needs a function numbr")
  refused(paste0("data,", start, ",1,none,1,1"), "blank")
  refused(paste0("task,", start, "1,1,none,1,1"), "called `task`")
  together <- "n,precision_measure,sample_size_rule,first,batch,measured_together\n"
  refused(paste0(together, "1,none,square_root,1,1,"), "must be blank")
  refused(paste0(together, "1,none,,4,2,a\n2,mcse,square_root,6,3,a"), "measured together need")
  refused(paste0(together, "1,mcse,square_root,4,2,a\n2,mcse,other,6,3,a"), "together need")
})

test_that("the columns on how much to run are the same in every plan, in one order", {
  refused <- function(columns, why) {
    plan <- paste0(toString(columns), "\n", toString(rep(1, length(columns))))
    expect_error(read_plan(fake_project(gsub(", ", ",", plan), complete = FALSE)), why)
  }
  refused(c("data", "n", how_much[-2]), "the columns must be precision_measure, precision_target")
  refused(c("data", "n", how_much[c(1, 3, 2, 4:6)]), "in this order")
  refused(c("data", "n"), "the columns must be")
  refused(c("n", "data", how_much), "first column must be `data`")
  # a study's own columns may follow
  own <- paste0("data,n,", toString(how_much), ",own\nnumber,1,mcse,0.1,square_root,1,1,,5")
  plan <- read_plan(fake_project(gsub(", ", ",", own), complete = FALSE))
  expect_named(design_of(plan, 1), c("data", "n"))
  expect_equal(plan$own, 5)
})
