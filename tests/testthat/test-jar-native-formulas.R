# Engine results against the published definitions (SI Tables SM-4, SM-6 to
# SM-11). Each test states where the engine agrees with the paper and where it
# does not; differences are listed in vignettes/articles/jar-engine.Rmd under the ID given.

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

# D016, D017: recover S and K from the output alone. The engine's formulas are
# compared with alternatives here, not assumed.
si_codes <- c("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER",
              "THR", "TRP", "TYR", "VAL")
moment_property <- function(values) stats::setNames(as.double(values), si_codes)  # in the order of si_residues
moment_run <- function(sequences, tags, properties, groups = list()) {
  env <- native_contract_environment()
  warned <- 0L
  result <- withCallingHandlers(
    jar_run(sequences, tags = tags, engine = pdc_engine(env$jar), java = env$java, decimals = -1,
            properties = properties, groups = groups),
    protdcal_kurtosis_warning = function(w) {
      warned <<- warned + 1L
      invokeRestart("muffleWarning")
    })
  expect_identical(warned, as.integer(any(endsWith(tags, "_K"))))  # every real run with K warns once
  result$data
}
# Irregular but reproducible sequences.
pseudo_sequences <- function(sizes) {
  stats::setNames(vapply(sizes, function(n) {
    i <- seq_len(n)
    paste(si_residues[(7 * i^2 + 3 * i + n + i %/% 7) %% 20 + 1], collapse = "")
  }, character(1)), paste0("n", sizes))
}
# Fixed order of residue types in each group.
visit_types <- c(PRT = "ARNDCQEGHILKMFPSTWYV", AHR = "ALMCQKHE", BSR = "IVFWTY", RTR = "PNGSD", UCR = "NCSTYQ", ARM = "FWYH",
                 ALR = "PIAVLMG", NPR = "PIAVLFWMG", PLR = "NCSTYQKHRDE")
# Equal residues are visited in the iteration order of a java.util.Hashtable with
# the keys "", "M0", "K1", ... (Java string hashes; growth from 11 at 3/4 load).
hashtable_order <- function(letters) {
  size <- 11
  slots <- vector("list", size)
  put <- function(key) {
    hash <- Reduce(function(h, code) (h * 31 + code) %% 2^32, utf8ToInt(key), 0) %% 2^31
    slot <- hash %% size + 1
    slots[[slot]] <<- c(key, slots[[slot]])
  }
  keys <- c("", paste0(letters, seq_along(letters) - 1L))
  for (i in seq_along(keys)) {
    if (i - 1 >= floor(size * 0.75)) {
      old <- slots
      size <- 2 * size + 1
      slots <- vector("list", size)
      for (slot in rev(seq_along(old))) for (key in old[[slot]]) put(key)
    }
    put(keys[[i]])
  }
  order <- match(unlist(rev(slots)), keys) - 1L
  order[order > 0L]
}
visiting_order <- function(letters, group) {
  types <- strsplit(visit_types[[group]], "")[[1L]]
  first <- hashtable_order(letters)
  first <- first[letters[first] %in% types]
  first[order(match(letters[first], types))]
}
electrotopological <- function(x) {
  i <- seq_along(x)
  vapply(i, function(j) x[[j]] + sum((x[[j]] - x) / (abs(j - i) + 1)^2), numeric(1))
}

test_that("the skewness and kurtosis sums are recovered from the output (D016, D017)", {
  sizes <- c(2:12, 20L, 40L, 78L, 150L)
  sequences <- pseudo_sequences(sizes)
  values <- stats::setNames(c(1.3, -0.7, 2.1, 0.4, -1.9, 0.8, -0.2, 3.3, -2.6, 0.1, 1.7, -1.1, 0.6, -0.4, 2.8, -3.1, 0.9, -1.4,
                              1.1, -0.9), si_residues)
  out <- moment_run(sequences, paste0("rnd_NO_PRT_", c("S", "K", "V")), list(rnd = moment_property(values)))
  expect_identical(out$rnd_NO_PRT_S[[1L]], -9999)         # n = 2
  expect_identical(out$rnd_NO_PRT_K[1:2], c(-9999, -9999)) # n = 2, 3
  for (i in seq_along(sizes)[-1L]) {
    n <- sizes[[i]]
    x <- values[strsplit(sequences[[i]], "")[[1L]]]
    d <- x - mean(x)
    v <- out$rnd_NO_PRT_V[[i]]
    # Skewness: the factor between the sum of cubes and the output is n - 2.
    # The SI has (n - 1)(n - 2)/n.
    expect_equal(sum(d^3) / (out$rnd_NO_PRT_S[[i]] * v^1.5), n - 2, tolerance = 1e-8, info = paste("S", n))
    if (n < 4L) next
    # Kurtosis: solve the published formula for X4 and see which sum it is.
    x4 <- (out$rnd_NO_PRT_K[[i]] * (n - 1) * (n - 2) * (n - 3) * v^2 + 3 * (n - 1) * sum(d^2)^2) / (n * (n + 1))
    by_type <- d[order(match(names(x), si_residues))]
    expect_equal(x4, sum(cumsum(by_type^2)^2), tolerance = 1e-8, info = paste("X4", n))
    expect_gt(abs(x4 / sum(d^4) - 1), 0.5)  # clearly not the published sum
    expect_equal(out$rnd_NO_PRT_K[[i]], engine_kurtosis(unname(by_type)), tolerance = 1e-8, info = paste("K", n))
  }
  # A constant property has no variance: both are undefined.
  flat <- moment_run(c(a = "ARNDC"), c("flat_NO_PRT_S", "flat_NO_PRT_K"), list(flat = moment_property(rep(2, 20))))
  expect_identical(c(flat$flat_NO_PRT_S, flat$flat_NO_PRT_K), c(-9999, -9999))
})

test_that("kurtosis reveals the order in which residues are visited (D017)", {
  spikes <- lapply(1:20, function(i) moment_property(as.numeric(1:20 == i)))
  names(spikes) <- paste0("spike", 1:20)
  sequences <- c(forward = paste(si_residues, collapse = ""), reverse = paste(rev(si_residues), collapse = ""),
                 mixed = "CKEDIGLPTSWMHVRFYANQ")
  members <- c(visit_types, whole = visit_types[["PRT"]])
  spike <- function(group) {
    paste0("spike", match(strsplit(members[[group]], "")[[1L]], si_residues), "_NO_", group, "_K")
  }
  out <- moment_run(sequences, unlist(lapply(names(members), spike)), spikes, list(whole = cbind(1, 20)))
  visited <- function(row, group) {
    types <- strsplit(members[[group]], "")[[1L]]
    n <- length(types)
    at_position <- vapply(seq_len(n), function(p) engine_kurtosis(replace(rep(-1 / n, n), p, 1 - 1 / n)), numeric(1))
    k <- unlist(out[row, spike(group)])
    position <- vapply(k, function(value) which.min(abs(at_position - value)), integer(1))
    expect_equal(unname(k), at_position[position], tolerance = 1e-8)
    paste(types[order(position)], collapse = "")
  }
  for (i in seq_along(sequences)) {
    # Built-in groups: a fixed order of residue types. Range group: the sequence.
    for (group in names(visit_types)) expect_identical(visited(i, group), visit_types[[group]], info = group)
    expect_identical(visited(i, "whole"), sequences[[i]])
  }
})

test_that("kurtosis and skewness are exact for real sequences, groups, ES and large sizes (D016, D017, D027)", {
  sizes <- c(8L, 9L, 17L, 35L, 36L, 120L, 1292L, 1293L, 3000L)
  sequences <- c(ends = "AWAGAGA", protein = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR",
                 pseudo_sequences(sizes))
  groups <- c("PRT", "NPR", "PLR", "UCR")
  grid <- expand.grid(group = groups, modifier = c("NO", "ES"), stringsAsFactors = FALSE)
  out <- moment_run(sequences, c(paste("Mw", grid$modifier, grid$group, "K", sep = "_"),
                                 paste("Mw", grid$modifier, grid$group, "S", sep = "_")), list())
  for (id in names(sequences)) {
    letters <- strsplit(sequences[[id]], "")[[1L]]
    mass <- unname(si_properties[letters, "Mw"])
    values <- list(NO = mass, ES = electrotopological(mass))
    for (i in seq_len(nrow(grid))) {
      x <- values[[grid$modifier[[i]]]][visiting_order(letters, grid$group[[i]])]
      if (length(x) < 4L || stats::var(x) == 0) next
      column <- paste("Mw", grid$modifier[[i]], grid$group[[i]], sep = "_")
      actual <- unlist(out[out$FASTA_NAME == id, paste0(column, c("_K", "_S"))], use.names = FALSE)
      expect_equal(actual, c(engine_kurtosis(x - mean(x)), engine_skewness(x - mean(x))), tolerance = 1e-7,
                   info = paste(id, column))
    }
  }
  deviations <- function(id) {
    letters <- strsplit(sequences[[id]], "")[[1L]]
    mass <- unname(si_properties[letters, "Mw"])
    mass[visiting_order(letters, "PRT")] - mean(mass)
  }
  # Sizes of the differences, for the register: 78 residues.
  k <- stats::setNames(out$Mw_NO_PRT_K, out$FASTA_NAME)
  expect_equal(k[["protein"]], 2710.3627, tolerance = 1e-7)
  expect_equal(published_kurtosis(deviations("protein")), -0.2184057, tolerance = 1e-6)
  # D027: (n - 1)(n - 2)(n - 3) no longer fits in 32 bits from n = 1293.
  exact <- function(id) engine_kurtosis(deviations(id), wrap = prod)
  expect_equal(k[["n1292"]], exact("n1292"), tolerance = 1e-7)
  expect_gt(exact("n1293"), 0)
  expect_lt(k[["n1293"]], 0)
})

# D018: the property table against the sources cited by SI Table SM-4, in the
# order of si_residues. AAindex entries (genome.jp, read 2026-12-21):
reference_columns <- list(
  HP = c(1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2),  # KYTJ820101
  IP = c(6.00, 10.76, 5.41, 2.77, 5.05, 5.65, 3.22, 5.97, 7.59, 6.02, 5.98, 9.74, 5.74, 5.48, 6.30, 5.68, 5.66, 5.89, 5.66,
         5.96),                                                                                                          # ZIMJ680104
  Pa = c(1.29, 0.96, 0.90, 1.04, 1.11, 1.27, 1.44, 0.56, 1.22, 0.97, 1.30, 1.23, 1.47, 1.07, 0.52, 0.82, 0.82, 0.99, 0.72, 0.91),
  Pb = c(0.90, 0.99, 0.76, 0.72, 0.74, 0.80, 0.75, 0.92, 1.08, 1.45, 1.02, 0.77, 0.97, 1.32, 0.64, 0.95, 1.21, 1.14, 1.25, 1.49),
  Pt = c(0.77, 0.88, 1.28, 1.41, 0.81, 0.98, 0.99, 1.64, 0.68, 0.51, 0.58, 0.96, 0.41, 0.59, 1.91, 1.32, 1.04, 0.76, 1.05, 0.47),
  Pt_unweighted = c(0.79, 0.90, 1.25, 1.47, 0.79, 0.92, 1.02, 1.67, 0.81, 0.50, 0.57, 0.99, 0.51, 0.77, 1.78, 1.30, 0.97, 0.79,
                    0.93, 0.46))                                         # LEVM780101, LEVM780102, LEVM780103, LEVM780106
# Hellberg et al. 1987 z-scales as reproduced by the PQsarDB amino acid page
# (i.uestc.edu.cn); the original article was not accessible.
reference_z <- matrix(c(0.07, -1.73, 0.09, 2.88, 2.52, -3.44, 3.22, 1.45, 0.84, 3.64, 1.13, 2.36, 0.71, -0.97, 4.13,
                        2.18, 0.53, -1.14, 3.08, 0.39, -0.07, 2.23, -5.36, 0.3, 2.41, 1.74, 1.11, -4.44, -1.68, -1.03,
                        -4.19, -1.03, -0.98, 2.84, 1.41, -3.14, -2.49, -0.27, -0.41, -4.92, 1.3, 0.45, -1.22, 0.88, 2.23,
                        1.96, -1.63, 0.57, 0.92, -2.09, -1.4, -4.75, 3.65, 0.85, -1.39, 2.32, 0.01, -2.69, -2.53, -1.29),
                      ncol = 3L, byrow = TRUE, dimnames = list(si_residues, c("Z1", "Z2", "Z3")))
exchange_gln_glu <- function(x) x[c(1:5, 7L, 6L, 8:20)]

test_that("GLN and GLU are exchanged in IP, Pa, Pb and Z1-Z3, and only there (D018)", {
  # Exact equality once the two rows are exchanged back; no other difference.
  for (column in c("Pa", "Pb")) {
    expect_identical(unname(si_properties[, column]), exchange_gln_glu(reference_columns[[column]]), info = column)
  }
  for (column in c("Z1", "Z2", "Z3")) {
    expect_identical(unname(si_properties[, column]), exchange_gln_glu(unname(reference_z[, column])), info = column)
  }
  expect_identical(unname(si_properties[, "HP"]), reference_columns$HP)  # GLN = GLU: an exchange would not show
  # The SI cites Lehninger for IP; Zimmerman differs in five other residues by
  # up to 0.21, but agrees with chemistry: GLU, an acid, has the low value.
  ip <- unname(si_properties[, "IP"])
  expect_identical(ip[6:7], rev(reference_columns$IP[6:7]))
  expect_identical(si_residues[abs(ip - reference_columns$IP) > 1e-9], c("A", "C", "Q", "E", "P", "T", "V"))
  # Pt is exactly neither Levitt turn scale, exchanged or not: source open.
  pt <- unname(si_properties[, "Pt"])
  expect_identical(sum(abs(pt - reference_columns$Pt) > 1e-9), 11L)
  expect_lte(max(abs(pt - reference_columns$Pt)), 0.02 + 1e-9)
  expect_identical(sum(abs(pt - reference_columns$Pt_unweighted) > 1e-9), 20L)
  expect_false(isTRUE(all.equal(pt, exchange_gln_glu(reference_columns$Pt))))
  # A plausible mechanism: sorting by English name and by three-letter code
  # differ exactly in these two residues (Glutamic acid < Glutamine, GLN < GLU).
  english <- c("Alanine", "Arginine", "Asparagine", "Aspartic acid", "Cysteine", "Glutamine", "Glutamic acid", "Glycine",
               "Histidine", "Isoleucine", "Leucine", "Lysine", "Methionine", "Phenylalanine", "Proline", "Serine", "Threonine",
               "Tryptophan", "Tyrosine", "Valine")
  by_name <- si_residues[order(english, method = "radix")]
  expect_identical(by_name, exchange_gln_glu(si_residues[order(si_codes, method = "radix")]))

  # Effect on descriptors: the engine's built-in values against the same
  # properties with the two rows exchanged back, supplied as custom properties.
  corrected <- lapply(c(IP = "IP", Pa = "Pa", Pb = "Pb", Z1 = "Z1"), function(p) moment_property(exchange_gln_glu(si_properties[, p])))
  names(corrected) <- paste0(names(corrected), "c")
  sequences <- c(ubiquitin = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",  # 6 GLN, 6 GLU
                 protein = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR")  # 7 GLN, 5 GLU
  grid <- expand.grid(invariant = c("Ar", "V", "MX"), group = c("PRT", "NCR", "UCR", "AHR"), modifier = c("NO", "ES"),
                      property = c("IP", "Pa", "Pb", "Z1"), stringsAsFactors = FALSE)
  tags <- with(grid, paste(property, modifier, group, invariant, sep = "_"))
  fixed <- with(grid, paste(paste0(property, "c"), modifier, group, invariant, sep = "_"))
  out <- moment_run(sequences, c(tags, fixed), corrected)
  engine <- as.matrix(out[tags])
  right <- as.matrix(out[fixed])
  dimnames(engine) <- dimnames(right) <- list(out$FASTA_NAME, tags)
  changed <- abs(engine - right) > 1e-9
  expect_identical(sum(changed), 148L)  # of 192
  # Equal GLN and GLU counts hide the error in whole-protein values without ES...
  expect_false(any(changed["ubiquitin", grepl("_NO_PRT_", tags)]))
  expect_equal(engine["protein", "IP_NO_PRT_Ar"] - right["protein", "IP_NO_PRT_Ar"], -0.0623, tolerance = 1e-3)
  # ...but not in groups that hold only one of them: NCR = ASP, GLU; UCR holds GLN.
  expect_equal(unname(c(engine["ubiquitin", "IP_NO_NCR_Ar"], right["ubiquitin", "IP_NO_NCR_Ar"])), c(4.3409, 3.0155),
               tolerance = 1e-4)
  expect_identical(unname(c(engine[, "IP_NO_NCR_MX"], right[, "IP_NO_NCR_MX"])), c(5.65, 5.65, 3.22, 3.22))
  expect_equal(unname(c(engine["ubiquitin", "IP_ES_NCR_Ar"], right["ubiquitin", "IP_ES_NCR_Ar"])), c(2.2643, -0.7370),
               tolerance = 1e-4)
  expect_equal(unname(c(engine["protein", "Z1_NO_UCR_Ar"], right["protein", "Z1_NO_UCR_Ar"])), c(2.1759, 1.8053),
               tolerance = 1e-4)
})
