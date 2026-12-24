## A project in a temporary folder with one made-up study. A dataset is one
## random number, so the MCSE is the SD of the numbers / sqrt(datasets).
fake_code <- "
draw <- function(n) rnorm(1, sd = n)
run_one <- function(design, dataset) data.frame(n = design$n, value = draw(design$n))
judge <- function(rows, plan) {
  data.frame(mcse = sd(rows$value) / sqrt(nrow(rows)), target = plan$max_mcse[1])
}
summarise_study <- function(rows) aggregate(value ~ n, rows, mean)
"

fake_plan <- "n,stop,first,batch,max_mcse\n1,mcse,10,5,0.2\n2,mcse,10,5,0.4"

fake_project <- function(plan = fake_plan, code = fake_code, name = "fake") {
  folder <- tempfile("project-")
  for (part in c("plan", "studies")) dir.create(file.path(folder, part), recursive = TRUE)
  write_code(folder, code, name)
  write_plan(folder, plan, name)
}

write_code <- function(folder, code, name = "fake") {
  writeLines(code, file.path(folder, "studies", paste0(name, ".R")))
}

write_plan <- function(folder, plan, name = "fake") {
  file <- file.path(folder, "plan", paste0(name, ".csv"))
  writeLines(plan, file)
  file
}

project_of <- function(plan) dirname(dirname(plan))

quiet_run <- function(plan, ..., workers = 0, budget = 100) {
  suppressMessages(run_plans(plan, ..., workers = workers, budget = budget))
}

saved_files <- function(plan) {
  sort(list.files(file.path(project_of(plan), "batches"), "^batch_", recursive = TRUE))
}

## The content of every saved file, to see that nothing was touched
snapshot <- function(plan) {
  tools::md5sum(list.files(
    file.path(project_of(plan), "batches"), recursive = TRUE, full.names = TRUE
  ))
}
