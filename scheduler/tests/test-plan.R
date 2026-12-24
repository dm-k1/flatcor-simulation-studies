test_that("text stays text, numbers are doubles, and blank cells are left out of the design", {
  file <- write_plan(project_of(fake_project()), paste(
    "part,truth,n,q,stop,first,batch,target", "a b,true,100000,,count,2,1,0.1",
    "c,true,50,0.5,count,2,1,", sep = "\n"
  ))
  plan <- read_plan(file)
  expect_identical(plan$truth, c("true", "true"))
  expect_identical(
    design_of(plan, 1), list(data = "number", part = "a b", truth = "true", n = 100000)
  )
  expect_identical(plan$task, c("number_a-b_true_n100000", "number_c_true_n50_q0.5"))
})

test_that("a blank column fits with the numbers another plan has there", {
  blank <- read_plan(fake_project("n,x,stop,first,batch\n1,,count,1,1"))
  filled <- read_plan(fake_project("n,x,stop,first,batch\n1,2,count,1,1"))
  expect_identical(dplyr::bind_rows(blank, filled)$x, c(NA, 2))
})

test_that("a plan with a mistake is refused", {
  refused <- function(plan, why) expect_error(read_plan(fake_project(plan)), why)
  refused("name,stop,first,batch\na,count,1,1\nA,count,1,1", "same design")
  refused("n,stop,first,batch\n1,,1,1", "blank")
  misses <- function(plan, what) expect_error(open_study(fake_project(plan)), what)
  misses("n,stop,first,batch\n1,mcsse,1,1", "needs a function mcsse")
  misses("data,n,stop,first,batch\nnumbr,1,count,1,1", "needs a function numbr")
  refused("n,data,stop,first,batch\n1,,count,1,1", "blank")
  refused("n,stop,data,first,batch\n1,count,number,1,1", "before `stop`")
  refused("n,stop,first,batch\n1,count,1.5,1", "whole numbers")
  refused("n,stop,first\n1,count,1", "needs the columns")
  refused("n,first\n1,1", "needs the columns")
  refused("task,stop,first,batch\n1,count,1,1", "called `task`")
  refused(
    "n,stop,first,batch,measured_together\n1,count,4,2,a\n2,mcse,6,3,a", "need the same `stop`"
  )
})
