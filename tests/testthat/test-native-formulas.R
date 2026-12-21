# Engine results against the published definitions (SI Tables SM-4, SM-6 to
# SM-11). Each test states where the engine agrees with the paper and where it
# does not; differences are listed in ENGINE_DISCREPANCIES.md under the ID given.

si_residues <- strsplit("ARNDCQEGHILKMFPSTWYV", "")[[1L]]
# Table SM-4, read from the article supplement, rows ALA ... VAL as printed there.
si_properties <- matrix(c(
  71, 1.8, 6.01, 0.05, 0.07, -1.73, 0.09, 62.9, 1.29, 0.9, 0.78,
  156, -4.5, 10.76, 1.69, 2.88, 2.52, -3.44, 52.98, 0.96, 0.99, 0.88,
  114, -3.5, 5.41, 1.31, 3.22, 1.45, 0.84, 17.87, 0.9, 0.76, 1.28,
  115, -3.5, 2.77, 1.25, 3.64, 1.13, 2.36, 18.46, 1.04, 0.72, 1.41,
  103, 2.5, 5.07, 0.15, 0.71, -0.97, 4.13, 78.51, 1.11, 0.74, 0.8,
  128, -3.5, 3.22, 1.31, 3.08, 0.39, -0.07, 19.53, 1.44, 0.75, 1,
  129, -3.5, 5.65, 1.36, 2.18, 0.53, -1.14, 30.19, 1.27, 0.8, 0.97,
  57, -0.4, 5.97, 0.02, 2.23, -5.36, 0.3, 19.93, 0.56, 0.92, 1.64,
  137, -3.2, 7.59, 0.56, 2.41, 1.74, 1.11, 87.38, 1.22, 1.08, 0.69,
  113, 4.5, 6.02, 0.09, -4.44, -1.68, -1.03, 149.77, 0.97, 1.45, 0.51,
  113, 3.8, 5.98, 0.01, -4.19, -1.03, -0.98, 154.35, 1.3, 1.02, 0.59,
  128, -3.9, 9.74, 0.53, 2.84, 1.41, -3.14, 102.78, 1.23, 0.77, 0.96,
  131, 1.9, 5.74, 0.34, -2.49, -0.27, -0.41, 132.22, 1.47, 0.97, 0.39,
  147, 2.8, 5.48, 0.14, -4.92, 1.3, 0.45, 189.42, 1.07, 1.32, 0.58,
  97, -1.6, 6.48, 0.16, -1.22, 0.88, 2.23, 122.35, 0.52, 0.64, 1.91,
  87, -0.8, 5.68, 0.56, 1.96, -1.63, 0.57, 19.75, 0.82, 0.95, 1.33,
  101, -0.7, 5.87, 0.65, 0.92, -2.09, -1.4, 59.44, 0.82, 1.21, 1.03,
  186, -0.9, 5.89, 1.08, -4.75, 3.65, 0.85, 179.16, 0.99, 1.14, 0.75,
  163, -1.3, 5.66, 0.72, -1.39, 2.32, 0.01, 132.16, 0.72, 1.25, 1.05,
  99, 4.2, 5.97, 0.07, -2.69, -2.53, -1.29, 120.91, 0.91, 1.49, 0.47),
  nrow = 20L, byrow = TRUE,
  dimnames = list(si_residues, c("Mw", "HP", "IP", "ECI", "Z1", "Z2", "Z3", "ISA", "Pa", "Pb", "Pt")))
# Table SM-11.
si_groups <- list(AHR = "ACQEHLKM", BSR = "IFTWYV", RTR = "NDGPS", PCR = "RHK", NCR = "DE", UCR = "NCQSTY",
                  ARM = "HFWY", ALR = "AGILMPV", UFR = "GP", NPR = "AGILMFPWV", PLR = "RNDCQEHKSTY")

formula_heading <- paste("NAME", paste(pdc_property_order, collapse = " "))
# A property that is `values` on the first residues of `letters` and 0 elsewhere.
formula_property <- function(values, letters) {
  all <- stats::setNames(numeric(20), si_residues)
  all[letters] <- values
  c(formula_heading, paste("s", paste(all, collapse = " ")))
}

test_that("built-in properties and groups match SI Tables SM-4 and SM-11 (D018: GLN and GLU look swapped)", {
  env <- native_contract_environment()
  fasta <- as.vector(rbind(paste0(">", si_residues), si_residues))
  out <- native_batch(env, fasta, list(values = paste0(colnames(si_properties), "_NO_PRT_Ar"),
                                       groups = paste0("Mw_NO_", names(si_groups), "_N1")),
                      parameters = native_parameter_file(c(decimalNumbers = "6")))
  expect_length(out$stderr, 0L)
  engine <- matrix(native_fixture_number(out$tables$values), nrow = 20L)
  expect_equal(engine, unname(si_properties), tolerance = 1e-9)
  member <- out$tables$groups != "-9999"
  for (i in seq_along(si_groups)) {
    expect_setequal(rownames(member)[member[, i]], strsplit(si_groups[[i]], "")[[1L]])
  }
  # AAindex LEVM780101, LEVM780102 and ZIMJ680104 give the opposite assignment.
  published <- rbind(Q = c(Pa = 1.27, Pb = 0.80, IP = 5.65), E = c(1.44, 0.75, 3.22))
  expect_equal(unname(si_properties[c("E", "Q"), colnames(published)]), unname(published))
})

test_that("norms, means and dispersion follow the SI except N1, N3, S and K", {
  env <- native_contract_environment()
  letters <- c("A", "R", "N", "D", "C", "Q")
  values <- c(-3, -1, 0, 2, 5, -2)
  sequences <- c(mixed = "ARNDCQ", positive = "DCCDCDD", negative = "ARQ", five = "ARNDC",
                 long = "ARNDCQQDCAARNDCQDDCNRA")
  tags <- c("N1", "N2", "N3", "Ar", "P2", "P3", "V", "DE", "CV", "RA", "MN", "MX", "Q1", "Q2", "Q3", "I50", "S", "K")
  out <- native_batch(env, as.vector(rbind(paste0(">", names(sequences)), sequences)), list(a = paste0("s_NO_PRT_", tags)),
                      resources = list(PropertyIndices.idx = formula_property(values, letters)),
                      parameters = native_parameter_file(c(decimalNumbers = "10")))
  expect_length(out$stderr, 0L)
  root3 <- function(x) sign(x) * abs(x)^(1 / 3)
  running_kurtosis <- function(x) {
    n <- length(x)
    # D017: the engine sums the squared RUNNING total of squares, not d^4, with
    # the residues grouped by type (here in the order of `letters`).
    total <- cumsum((x - mean(x))^2)
    (n * (n + 1) * sum(total^2) - 3 * total[[n]]^2 * (n - 1)) / ((n - 1) * (n - 2) * (n - 3) * stats::sd(x)^4)
  }
  si_kurtosis <- function(x) {
    n <- length(x)
    d <- x - mean(x)
    (n * (n + 1) * sum(d^4) - 3 * sum(d^2)^2 * (n - 1)) / ((n - 1) * (n - 2) * (n - 3) * stats::sd(x)^4)
  }
  si_skewness <- function(x) {
    n <- length(x)
    n * sum((x - mean(x))^3) / ((n - 1) * (n - 2) * stats::sd(x)^3)
  }
  model <- function(x) {
    n <- length(x)
    percentile <- function(p) sort(x)[floor(p * n + 0.5 + 0.5)]  # [pN + 1/2], rounded half up
    c(N1 = sum(x), N2 = sqrt(sum(x^2)), N3 = root3(sum(x^3)), Ar = mean(x), P2 = sqrt(mean(x^2)), P3 = root3(mean(x^3)),
      V = stats::var(x), DE = stats::sd(x), CV = stats::sd(x) / mean(x), RA = diff(range(x)), MN = min(x), MX = max(x),
      Q1 = percentile(0.25), Q2 = percentile(0.5), Q3 = percentile(0.75), I50 = percentile(0.75) - percentile(0.25),
      S = si_skewness(x) * (n - 1) / n, K = if (n > 3) running_kurtosis(x) else -9999)
  }
  for (id in names(sequences)) {
    x <- values[sort(match(strsplit(sequences[[id]], "")[[1L]], letters))]
    expect_equal(unname(native_numbers(out$tables$a, id)), unname(model(x)[tags]), tolerance = 1e-7, info = id)
  }
  # The size of the differences, for the register.
  column <- function(id, tag) native_numbers(out$tables$a, id)[[paste0("s_NO_PRT_", tag)]]
  expect_identical(column("negative", "N1"), -6)  # D015: SM-6 gives +6
  expect_equal(si_skewness(values), 0.904003, tolerance = 1e-5)
  expect_equal(column("mixed", "S"), 0.753336, tolerance = 1e-5)
  expect_equal(si_kurtosis(values), 0.250269, tolerance = 1e-5)
  expect_equal(column("mixed", "K"), 30.646863, tolerance = 1e-5)
  # The same six values assigned to other residues: only K changes.
  swapped <- native_batch(env, c(">mixed", "ARNDCQ"), list(a = paste0("s_NO_PRT_", tags)),
                          resources = list(PropertyIndices.idx = formula_property(rev(values), letters)),
                          parameters = native_parameter_file(c(decimalNumbers = "10")))$tables$a
  differs <- abs(native_numbers(swapped, "mixed") - native_numbers(out$tables$a, "mixed")) > 1e-6
  expect_identical(tags[differs], "K")
})

test_that("information-content bin edges come from repeated addition of the bin width", {
  env <- native_contract_environment()
  sequences <- c(all = paste(si_residues, collapse = ""), long = paste0(
    "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR"), pair = "AC", small = "GAVLIP")
  # Lower and upper edge both advance by accumulated rounding, until the lower
  # edge passes the maximum; bins are [low, high).
  bin_counts <- function(x, k) {
    width <- abs(max(x) - min(x)) / k
    counts <- integer()
    low <- min(x)
    high <- low + width
    while (low <= max(x)) {
      counts <- c(counts, sum(x >= low & x < high))
      low <- high
      high <- high + width
    }
    counts[counts > 0L]
  }
  entropy <- function(x, k) {
    if (max(x) == min(x)) return(0)
    share <- bin_counts(x, k) / length(x)
    -sum(share * log2(share))
  }
  bins <- c(1:12, 20, 50, 97)
  indices <- colnames(si_properties)
  grid <- expand.grid(bins = bins, index = indices, stringsAsFactors = FALSE)
  tags <- c(paste0(grid$index, "_NO_PRT_MI", grid$bins), "HP_NO_PRT_TI7", "HP_NO_PRT_SI7")
  out <- native_batch(env, as.vector(rbind(paste0(">", names(sequences)), sequences)), list(a = tags),
                      parameters = native_parameter_file(c(decimalNumbers = "8")))
  expect_identical(colnames(out$tables$a), tags)
  textbook_differs <- 0L
  for (id in names(sequences)) {
    residues <- strsplit(sequences[[id]], "")[[1L]]
    values <- function(index) unname(si_properties[residues, index])
    expected <- mapply(function(k, index) entropy(values(index), k), grid$bins, grid$index)
    hp <- entropy(values("HP"), 7)
    n <- length(residues)
    expect_equal(unname(native_numbers(out$tables$a, id)), unname(c(expected, n * hp, hp / log2(n))), tolerance = 1e-7, info = id)
    # D001: with exactly k bins (maximum included in the last) results differ.
    textbook <- mapply(function(k, index) {
      x <- values(index)
      share <- tabulate(pmin(floor((x - min(x)) / (diff(range(x)) / k)), k - 1) + 1L) / length(x)
      -sum(ifelse(share > 0, share * log2(share), 0))
    }, grid$bins, grid$index)
    textbook_differs <- textbook_differs + sum(abs(textbook - expected) > 1e-6)
  }
  expect_gt(textbook_differs, 100L)
})

test_that("a silently dropped tag mislabels later information-content columns (D010)", {
  env <- native_contract_environment()
  out <- native_batch(env, c(">a", paste(si_residues, collapse = "")), list(
    clean = c("Mw_NO_PRT_MI7", "Mw_NO_PRT_Ar"), after_norm = c("Mw_NO_ALA_Ar", "Mw_NO_PRT_MI7", "Mw_NO_PRT_Ar"),
    after_bins = c("Mw_NO_ALA_SI5", "Mw_NO_PRT_MI7"), gap = c("Gw(U)_NO_ALA_N1", "Mw_NO_PRT_MI7")))
  expect_length(out$stderr, 0L)
  first <- function(name) out$tables[[name]]["a", 1L, drop = FALSE]
  expect_identical(colnames(out$tables$clean), c("Mw_NO_PRT_MI7", "Mw_NO_PRT_Ar"))
  expect_identical(colnames(out$tables$after_norm), c("Mw_NO_PRT_MI50", "Mw_NO_PRT_Ar"))
  expect_identical(colnames(out$tables$after_bins), "Mw_NO_PRT_MI5")
  expect_identical(colnames(out$tables$gap), "Mw_NO_PRT_MI50")
  # The value is the requested MI7 under a wrong label, not a real MI5 or MI50.
  for (name in c("after_norm", "after_bins", "gap")) expect_identical(unname(first(name)), unname(first("clean")), info = name)
  real <- native_batch(env, c(">a", paste(si_residues, collapse = "")), list(a = c("Mw_NO_PRT_MI5", "Mw_NO_PRT_MI50")))$tables$a
  expect_false(any(real == first("clean")[[1L]]))
})
