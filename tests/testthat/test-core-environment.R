test_that("tracked Conda environment specification is valid YAML", {
  path <- test_path("..", "..", "environment.yml")
  skip_if_not(file.exists(path), "Development environment specification is not included in package builds")
  skip_if_not_installed("yaml")
  env <- yaml::read_yaml(path)
  expect_identical(env$name, "protdcal-dev")
  expect_true(is.character(unlist(env$dependencies)))
  expect_true(all(c("r-base=4.4", "openjdk=8", "perl=5.32", "r-zip", "r-digest") %in% unlist(env$dependencies)))
})
