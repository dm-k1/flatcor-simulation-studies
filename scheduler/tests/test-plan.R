test_that("text stays text, numbers are doubles, and blank cells are left out of the design", {
  file <- write_plan(project_of(fake_project()), paste(
    "part,truth,n,q,stop,first,batch,max_mcse", "a b,true,100000,,count,2,1,0.1",
    "c,true,50,0.5,count,2,1,", sep = "\n"
  ))
  plan <- read_plan(file)
  expect_identical(plan$truth, c("true", "true"))
  expect_identical(design_of(plan, 1), list(part = "a b", truth = "true", n = 100000))
  expect_identical(plan$task, c("a-b_true_n100000", "c_true_n50_q0.5"))
})

test_that("only a task that stops itself gets the columns after `stop`", {
  plan <- read_plan(fake_project("n,stop,first,max_mcse\n1,inside,1000,0.1"))
  expect_identical(design_of(plan, 1), list(n = 1))
  expect_named(design_of(plan, 1, all_columns = TRUE), c("n", "stop", "first", "max_mcse"))
})

test_that("a plan with a mistake is refused", {
  refused <- function(plan, why) expect_error(read_plan(fake_project(plan)), why)
  refused("name,stop,first,batch\na,count,1,1\nA,count,1,1", "same design")
  refused("n,stop,first,batch\n1,mcsse,1,1", "mcse, count or inside")
  refused("n,stop,first,batch\n1,count,1.5,1", "whole numbers")
  refused("n,stop,first\n1,count,1", "whole numbers")
  refused("n,first\n1,1", "needs the columns")
  refused("task,stop,first,batch\n1,count,1,1", "called `task`")
  refused(
    "n,stop,first,batch,judged_together\n1,count,4,2,a\n2,mcse,6,3,a", "need the same `stop`"
  )
})
