test_that("default parameters are represented explicitly", {
  parameters <- pdc_parameters()

  expect_s3_class(parameters, "protdcal_parameters")
  expect_equal(parameters$t_cont, 4)
  expect_equal(parameters$s_cont, 8)
  expect_equal(parameters$n, 3)
  expect_equal(parameters$percent_area, 5)
  expect_equal(parameters$dHSG, 9.4)
  expect_equal(parameters$intervals, 50)
  expect_equal(parameters$decimals, 3)
})

test_that("parameter boundaries are validated", {
  expect_error(pdc_parameters(n = 0), class = "protdcal_invalid_parameters")
  expect_error(pdc_parameters(percent_area = 101), class = "protdcal_invalid_parameters")
  expect_error(pdc_parameters(intervals = 0), class = "protdcal_invalid_parameters")
  expect_error(pdc_parameters(intervals = 2.5), class = "protdcal_invalid_parameters")
  expect_error(pdc_parameters(decimals = -2), class = "protdcal_invalid_parameters")
  expect_error(pdc_parameters(output_order = 2), class = "protdcal_invalid_parameters")
  expect_error(pdc_parameters(geometric_mean_option = 3), class = "protdcal_invalid_parameters")
})

test_that("non-finite and vector parameters are rejected", {
  expect_error(pdc_parameters(t_cont = NA_real_), class = "protdcal_invalid_argument")
  expect_error(pdc_parameters(s_cont = Inf), class = "protdcal_invalid_argument")
  expect_error(pdc_parameters(k = c(1, 2)), class = "protdcal_invalid_argument")
})
