# Are the published skewness S and kurtosis K (SI Table SM-8) a skewness and a
# kurtosis, and is the implemented K one? Pure mathematics: no engine needed.
# The engine's formulas are recovered in test-jar-native-formulas.R; the differences are
# D016 and D017 in vignettes/articles/jar-engine.Rmd.

# Moments about the mean, and the size-only factors of the standard estimators.
central <- function(x, p) mean((x - mean(x))^p)
fisher_g1 <- function(x) central(x, 3) / central(x, 2)^1.5
fisher_g2 <- function(x) central(x, 4) / central(x, 2)^2 - 3
# Population quantiles at evenly spaced probabilities: a deterministic sample
# whose moments approach those of the distribution.
quantile_sample <- function(q, n = 1e5) q(stats::ppoints(n))
laplace_quantile <- function(p) ifelse(p < 0.5, log(2 * p), -log(2 * (1 - p)))

test_that("the published S and K are the standard sample skewness G1 and excess kurtosis G2", {
  samples <- list(c(-3, -1, 0, 2, 5, -2), c(71, 156, 114, 115), c(1, 1, 1, 1, 9), c(0.3, -2, 7, 7, 7, 1.5, 4, -0.5, 2, 9.25),
                  (1:30)^2, sin(1:17) * exp(cos(1:17)))
  for (x in samples) {
    n <- length(x)
    # Ratios of unbiased cumulant estimators (k-statistics; Joanes and Gill
    # 1998, type 2; SAS, SPSS and the spreadsheet functions SKEW and KURT).
    k2 <- n / (n - 1) * central(x, 2)
    k3 <- n^2 / ((n - 1) * (n - 2)) * central(x, 3)
    k4 <- n^2 * ((n + 1) * central(x, 4) - 3 * (n - 1) * central(x, 2)^2) / ((n - 1) * (n - 2) * (n - 3))
    expect_equal(published_skewness(x), k3 / k2^1.5, tolerance = 1e-12)
    expect_equal(published_kurtosis(x), k4 / k2^2, tolerance = 1e-12)
    # The same, from Fisher's g1 and g2.
    expect_equal(published_skewness(x), fisher_g1(x) * sqrt(n * (n - 1)) / (n - 2), tolerance = 1e-12)
    expect_equal(published_kurtosis(x), ((n + 1) * fisher_g2(x) + 6) * (n - 1) / ((n - 2) * (n - 3)), tolerance = 1e-12)
    # D016: the engine's S is G1 * (n - 1)/n, between G1 and b1 = m3/s^3.
    expect_equal(engine_skewness(x), published_skewness(x) * (n - 1) / n, tolerance = 1e-12)
    b1 <- central(x, 3) / stats::sd(x)^3
    expect_true(abs(b1) <= abs(engine_skewness(x)) && abs(engine_skewness(x)) <= abs(published_skewness(x)))
  }
  # With the help page's standard deviation (division by n, D019) they would be
  # G1 and G2 times a size factor.
  x <- samples[[1L]]
  n <- length(x)
  s_n <- sqrt(central(x, 2))
  expect_equal(n * sum((x - mean(x))^3) / ((n - 1) * (n - 2) * s_n^3), published_skewness(x) * (n / (n - 1))^1.5)
})

test_that("both published statistics behave as shape measures; the engine's K does not", {
  x <- c(0.3, -2, 7, 7, 7, 1.5, 4, -0.5, 2, 9.25)
  shuffled <- x[c(4, 9, 1, 10, 6, 2, 8, 3, 7, 5)]
  for (f in list(published_skewness, published_kurtosis, engine_skewness, engine_kurtosis)) {
    expect_equal(f(5 + 3 * x), f(x), tolerance = 1e-12)  # location and scale
  }
  expect_equal(published_skewness(-x), -published_skewness(x))  # mirror image: sign
  expect_equal(published_kurtosis(-x), published_kurtosis(x))
  expect_equal(published_skewness(shuffled), published_skewness(x))  # order of the residues: no effect
  expect_equal(published_kurtosis(shuffled), published_kurtosis(x))
  expect_equal(engine_skewness(shuffled), engine_skewness(x))
  expect_gt(abs(engine_kurtosis(shuffled) / engine_kurtosis(x) - 1), 0.1)  # D017: order changes K
  symmetric <- c(-4, -1, 0, 0, 1, 4)
  expect_equal(published_skewness(symmetric), 0)
  expect_equal(engine_skewness(symmetric), 0)
})

test_that("G1 and G2 are bounded by the group size; the engine's K usually exceeds the bound", {
  for (n in c(4L, 5L, 8L, 20L, 78L)) {
    outlier <- c(rep(0, n - 1L), 1)  # the extreme case
    expect_equal(published_skewness(outlier), sqrt(n))
    expect_equal(published_kurtosis(outlier), n)
    if (n %% 2L == 0L) expect_equal(published_kurtosis(rep(0:1, n / 2L)), -2 * (n - 1) / (n - 3))
  }
  # No sample exceeds: |G1| <= sqrt(n), -2(n - 1)/(n - 3) <= G2 <= n.
  set.seed(20261221)
  worst <- 0
  for (i in 1:3000) {
    n <- sample(4:15, 1L)
    x <- stats::rexp(n)^sample(1:4, 1L) * sample(c(-1, 1), n, replace = TRUE)
    worst <- max(worst, abs(published_skewness(x)) / sqrt(n), published_kurtosis(x) / n,
                 -published_kurtosis(x) / (2 * (n - 1) / (n - 3)))
  }
  expect_lte(worst, 1 + 1e-9)
  # The engine's K of typical data is about n^2/3, out of reach of any kurtosis.
  for (n in c(10L, 78L, 500L)) {
    x <- stats::rnorm(n)
    expect_gt(engine_kurtosis(x), n)
  }
})

test_that("G1 and G2 recover the shape of known distributions; the engine's K returns the size instead", {
  n <- 1e5
  set.seed(1)
  order <- sample(n)
  shapes <- list(normal = list(stats::qnorm, 0, 0), uniform = list(stats::qunif, 0, -1.2),
                 laplace = list(laplace_quantile, 0, 3), exponential = list(stats::qexp, 2, 6))
  for (name in names(shapes)) {
    x <- quantile_sample(shapes[[name]][[1L]], n)[order]
    expect_equal(published_skewness(x), shapes[[name]][[2L]], tolerance = 0.01, info = name)
    expect_equal(published_kurtosis(x), shapes[[name]][[3L]], tolerance = 0.03, info = name)
    expect_equal(engine_skewness(x, wrap = prod), shapes[[name]][[2L]], tolerance = 0.01, info = name)
    # Excess kurtosis from -1.2 to 6, but K is n^2/3 within 1% for all four.
    expect_equal(engine_kurtosis(x, wrap = prod) / (n^2 / 3), 1, tolerance = 0.01, info = name)
  }
})

test_that("G2 is unbiased for normal samples, as its size factors intend; the engine's K grows with n^2", {
  set.seed(7)
  for (n in c(5L, 10L, 30L)) {
    x <- matrix(stats::rnorm(20000L * n), ncol = n)
    d <- x - rowMeans(x)
    m2 <- rowMeans(d^2)
    g2 <- rowMeans(d^4) / m2^2 - 3
    big_g2 <- ((n + 1) * g2 + 6) * (n - 1) / ((n - 2) * (n - 3))
    expect_lt(abs(mean(big_g2)), 0.06)
    expect_lt(abs(mean(g2) + 6 / (n + 1)), 0.03)  # biased without them: E(g2) = -6/(n + 1)
    expect_equal(big_g2[1:20], apply(x[1:20, ], 1L, published_kurtosis), tolerance = 1e-10)
    engine <- apply(x[1:2000, ], 1L, engine_kurtosis)
    expect_gt(mean(engine), n^2 / 3)
  }
})
