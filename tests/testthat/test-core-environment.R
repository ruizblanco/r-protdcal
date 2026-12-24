test_that("tracked Conda environment specification is valid YAML", {
  path <- test_path("..", "..", "environment.yml")
  skip_if_not(file.exists(path), "Development environment specification is not included in package builds")
  skip_if_not_installed("yaml")
  env <- yaml::read_yaml(path)
  expect_identical(env$name, "protdcal-dev")
  expect_true(is.character(unlist(env$dependencies)))
  deps <- unlist(env$dependencies)
  expect_true(all(c("r-base=4.4", "openjdk=8", "r-testthat", "r-withr", "r-zip", "pandoc") %in% deps))
  # Every package the package imports or suggests (except protdcaljar, from
  # GitHub, and those that come with R) is in the environment.
  desc <- read.dcf(test_path("..", "..", "DESCRIPTION"), fields = c("Imports", "Suggests"))
  needed <- trimws(sub("\\(.*", "", unlist(strsplit(paste(desc, collapse = ","), ","))))
  needed <- setdiff(needed[nzchar(needed)], c("parallel", "stats", "utils", "protdcaljar"))
  expect_true(all(paste0("r-", tolower(needed)) %in% deps), info = paste(needed, collapse = ", "))
  expect_false(any(startsWith(deps, "perl")))
})
