# Skewness and kurtosis as published (SI Table SM-8) and as implemented by
# ProtDCal 4.0 (D016, D017, D027 in vignettes/articles/jar-engine.Rmd). Each function takes
# the values of one group in the order in which the engine visits them; the
# deviations from the mean are taken here.

# The engine multiplies sizes as 32-bit integers, which wrap around.
int32 <- function(...) Reduce(function(a, b) (a * b + 2^31) %% 2^32 - 2^31, c(...))

published_skewness <- function(x) {
  n <- length(x)
  d <- x - mean(x)
  n * sum(d^3) / ((n - 1) * (n - 2) * stats::sd(x)^3)
}
published_kurtosis <- function(x) {
  n <- length(x)
  d <- x - mean(x)
  (n * (n + 1) * sum(d^4) - 3 * sum(d^2)^2 * (n - 1)) / ((n - 1) * (n - 2) * (n - 3) * stats::sd(x)^4)
}
engine_skewness <- function(x, wrap = int32) {
  n <- length(x)
  d <- x - mean(x)
  n * sum(d^3) / (wrap(n, n - 2) * (sum(d^2) / (n - 1))^1.5)
}
# The published formula, except that the sum of fourth powers is a sum of
# squared running totals of the squares.
engine_kurtosis <- function(x, wrap = int32) {
  n <- length(x)
  running <- cumsum((x - mean(x))^2)
  total <- running[[n]]
  (wrap(n, n + 1) * sum(running^2) - 3 * total^2 * (n - 1)) / (wrap(n - 1, n - 2, n - 3) * (total / (n - 1))^2)
}
