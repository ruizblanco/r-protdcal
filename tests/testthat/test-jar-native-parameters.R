# C02: which parameters, tag suffixes and resource files determine sequence results.
#
# Observations of ONE characterized JAR on small FASTA fixtures (see
# NATIVE_CONTRACT.md section 7). The numeric models below are written from the
# published formulae and residue masses, not from engine output. Weighted or 3D
# configurations are never executed; "modifiers" here act on sequence indices.

context_fasta <- c(">alpha", "ACDEFGHIKLMNPQRSTVWY", ">beta", "AAAAAGGGGGWWYKRRMMMMLLLVVILNNQSTAA")
residue_mass <- c(A = 71, C = 103, D = 115, E = 129, F = 147, G = 57, H = 137, I = 113, K = 128, L = 113,
                  M = 131, N = 114, P = 97, Q = 128, R = 156, S = 87, T = 101, V = 99, W = 186, Y = 163)
residue_groups <- c(A = "ALA", C = "CYS", D = "ASP", E = "GLU", F = "PHE", G = "GLY", H = "HIS", I = "ILE",
                    K = "LYS", L = "LEU", M = "MET", N = "ASN", P = "PRO", Q = "GLN", R = "ARG", S = "SER",
                    T = "THR", V = "VAL", W = "TRP", Y = "TYR")
property_header <- "NombreIDX  ALA ARG ASN ASP CYS GLN GLU GLY HYS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL"
property_row <- function(name, values) paste(name, paste(values, collapse = " "))

neighbours <- function(i, k, n) Filter(function(j) j >= 1 && j <= n, c(i - k, i + k))
# x_i times the sum of its neighbours at distance k; residues without one keep `x`.
autocorrelation <- function(x, k, scale = 1) {
  n <- length(x)
  vapply(seq_len(n), function(i) {
    j <- neighbours(i, k, n)
    if (length(j)) x[[i]] * sum(x[j]) / scale else x[[i]]
  }, numeric(1))
}
modifier_models <- list(
  ES = function(x) {
    i <- seq_along(x)
    vapply(i, function(a) x[[a]] + sum((x[[a]] - x) / (abs(a - i) + 1)^2), numeric(1))
  },
  AC2 = function(x) autocorrelation(x, 2),
  AC5 = function(x) autocorrelation(x, 5),
  AC19 = function(x) autocorrelation(x, 19),
  GR2 = function(x) autocorrelation(x, 2, scale = 2 * length(x)),
  GR25 = function(x) autocorrelation(x, 25, scale = 25 * length(x)),
  KH1 = sqrt,
  KH3 = function(x) {
    out <- numeric(length(x))
    for (size in 1:3) for (start in seq_len(length(x) - size + 1L)) {
      segment <- seq(start, length.out = size)
      out[segment] <- out[segment] + prod(x[segment])^(1 / (2 * size))
    }
    out
  },
  IB = function(x) {
    n <- length(x)
    s <- vapply(seq_len(n), function(i) x[[i]] + sum(x[neighbours(i, 1, n)]), numeric(1))
    vapply(seq_len(n), function(i) (n - 1) / 2 * sum(1 / sqrt(s[[i]] * s[neighbours(i, 1, n)])), numeric(1))
  })

test_that("IDL results depend on only three parameter.cfg keys for suffixed sequence tags", {
  env <- native_contract_environment()
  tags <- c("Mw_NO_PRT_Ar", "Gw(U)_NO_PRT_G", "Gw(U)_NO_PRT_M", "Mw_NO_PRT_MI5", "HP_NO_PRT_SI50",
            "Mw_ES_ALA_N1", "Mw_AC2_ALA_N1", "Mw_GR2_ALA_N1", "Mw_KH2_ALA_N1", "Mw_IB_ALA_N1")
  run <- function(...) native_batch(env, context_fasta, list(a = tags), parameters = native_parameter_file(c(...)))
  base <- run()
  expect_length(base$stderr, 0L)
  expect_identical(colnames(base$tables$a), tags)
  ignored <- c(t_cont = "1.0", s_cont = "1.0", n = "1.5", percentArea = "50.0", dHSG = "7.6", k = "1",
               intervals = "7", subGraphNumber = "1", windexID = "4", outputOrder = "0")
  for (key in names(ignored)) {
    expect_identical(run(ignored[key])$tables$a, base$tables$a, info = key)
  }
  changed <- function(...) {
    other <- run(...)$tables$a
    expect_identical(dimnames(other), dimnames(base$tables$a))
    colnames(other)[colSums(other != base$tables$a) > 0]
  }
  expect_identical(changed(geometricMeanOption = "2"), "Gw(U)_NO_PRT_G")
  expect_identical(changed(armonicMeanOption = "2"), "Gw(U)_NO_PRT_M")
  expect_identical(changed(decimalNumbers = "6"), tags)
})

test_that("parameter.cfg is positional: names are ignored and bad files silently change the run", {
  env <- native_contract_environment()
  run <- function(lines) {
    out <- native_batch(env, context_fasta, list(a = c("Mw_NO_PRT_Ar", "Gw(U)_NO_PRT_G")), parameters = lines)
    expect_identical(out$result$status, 0L)
    expect_match(out$result$stdout, "concluded correctly", fixed = TRUE)
    out
  }
  default <- native_parameter_file()
  row <- function(out) unname(out$tables$a["alpha", ])
  normal <- run(default)
  expect_identical(row(normal), c("118.750", "-4.185"))
  # Renaming a key changes nothing: only the line position matters.
  renamed <- run(sub("^decimalNumbers", "nonsense", default))
  expect_identical(renamed$tables, normal$tables)
  expect_length(renamed$stderr, 0L)
  # An extra line shifts every later value with no diagnostic: here "4" is read
  # as the geometric-mean option and G becomes 0.
  shifted <- run(append(default, "unknownKey=4", after = 11L))
  expect_length(shifted$stderr, 0L)
  expect_identical(row(shifted), c("118.750", "0.000"))
  # A missing line or missing [Parameter] line discards the file: raw doubles.
  raw_double <- c("118.75", "-4.185446705765064")
  for (lines in list(default[-7L], default[-1L])) {
    out <- run(lines)
    expect_match(out$stderr[[1L]], "Error reading the parameter file.", fixed = TRUE)
    expect_identical(row(out), raw_double)
  }
  # A malformed value falls back to a default for that key.
  bad <- run(native_parameter_file(c(decimalNumbers = "abc")))
  expect_match(bad$stderr[[1L]], "Error reading \"decimalNumbers\" parameter.", fixed = TRUE)
  expect_identical(row(bad), raw_double)
  bad_k <- run(native_parameter_file(c(k = "2.5")))
  expect_match(bad_k$stderr[[1L]], "Error reading \"k\" parameter.", fixed = TRUE)
  expect_identical(bad_k$tables, normal$tables)
  # Out-of-range options are accepted without a message and give 0.
  out_of_range <- run(native_parameter_file(c(geometricMeanOption = "9")))
  expect_length(out_of_range$stderr, 0L)
  expect_identical(row(out_of_range), c("118.750", "0.000"))
  # -1 is full (raw double) precision.
  expect_identical(row(run(native_parameter_file(c(decimalNumbers = "-1")))), raw_double)
})

test_that("projects ignore parameter.cfg and use their own parameter lines", {
  env <- native_contract_environment()
  wild <- native_parameter_file(c(t_cont = "1.0", s_cont = "1.0", n = "1.0", percentArea = "50.0", dHSG = "7.6",
                                  k = "1", intervals = "7", subGraphNumber = "1", windexID = "4",
                                  decimalNumbers = "1", geometricMeanOption = "2", armonicMeanOption = "2",
                                  outputOrder = "0"))
  modified <- function(id, parameters = "4.0,8.0,5.0,9.4,3.0,50,2,3") {
    list(groups = "ALA", options = sprintf("3,0,0,%s,fasta,true", id), parameters = parameters)
  }
  projects <- list(
    base = list(indices = c("Mw", "Gw(U)"), groups = c("ALA", "PRT"),
                invariants = c("N1", "G", "M", "MI", "SI", "TI")),
    w0 = modified(0), w1 = modified(1), w2 = modified(2), w3 = modified(3), w4 = modified(4),
    k5 = modified(0, "4.0,8.0,5.0,9.4,3.0,50,5,3"), sub2 = modified(2, "4.0,8.0,5.0,9.4,3.0,50,5,2"),
    bins5 = list(invariants = "MI", parameters = "4.0,8.0,5.0,9.4,3.0,5,5,3"))
  normal <- native_batch(env, context_fasta, projects = projects)
  altered <- native_batch(env, context_fasta, projects = projects, parameters = wild)
  expect_length(normal$stderr, 0L)
  expect_identical(altered$tables, normal$tables)
  # The project's windexID, K, SubG and bins end up in the column labels.
  labels <- vapply(normal$tables[-1L], colnames, character(1))
  expect_identical(unname(labels), c("Mw_AC2_ALA_N1", "Mw_GR2_ALA_N1", "Mw_KH3_ALA_N1", "Mw_IB_ALA_N1",
                                     "Mw_ES_ALA_N1", "Mw_AC5_ALA_N1", "Mw_KH2_ALA_N1", "Mw_NO_PRT_MI5"))
})

test_that("the two mean options are swapped relative to the project header, with verified zero policies", {
  env <- native_contract_environment()
  # A, E, G, D carry 0, 2, 4, 8 (positional order: ALA=1, ASP=4, GLU=7, GLY=8).
  values <- numeric(20)
  values[c(4, 7, 8)] <- c(8, 2, 4)
  resources <- list(PropertyIndices.idx = c(property_header, property_row("q", values)))
  fasta <- c(">zero", "AEGD", ">allzero", "AAA", ">nozero", "EGD")
  run <- function(option) {
    parameters <- native_parameter_file(c(geometricMeanOption = option, armonicMeanOption = option, decimalNumbers = "6"))
    native_batch(env, fasta, list(a = c("q_NO_PRT_G", "q_NO_PRT_M")), resources = resources, parameters = parameters)$tables$a
  }
  tables <- lapply(c("0", "1", "2"), run)
  reciprocal <- 1 / 2 + 1 / 4 + 1 / 8
  # 0: zeros skipped but counted. 1: G becomes 0; M as option 0. 2: zeros removed.
  expected <- list(c(64^(1 / 4), 4 / reciprocal), c(0, 4 / reciprocal), c(64^(1 / 3), 3 / reciprocal))
  for (i in 1:3) {
    expect_equal(unname(native_numbers(tables[[i]], "zero")), expected[[i]], tolerance = 1e-6)
    expect_identical(unname(tables[[i]]["allzero", ]), c("0.000000", "-9999"))
    expect_identical(unname(tables[[i]]["nozero", ]), c("4.000000", "3.428571"))
  }
  # Project field 2 is headed "harmonicMeanType" but drives G; field 3 drives M.
  spec <- function(options) list(indices = "Gw(U)", invariants = c("G", "M"), options = options)
  projects <- native_batch(env, context_fasta, projects = list(
    base = spec("3,0,0,-1,fasta,true"), second = spec("3,2,0,-1,fasta,true"), third = spec("3,0,2,-1,fasta,true")))$tables
  expect_identical(unname(colSums(projects$second != projects$base) > 0), c(TRUE, FALSE))
  expect_identical(unname(colSums(projects$third != projects$base) > 0), c(FALSE, TRUE))
})

test_that("MI/SI/TI suffixes set the binning (k + 1 bins), independently of `intervals`", {
  env <- native_contract_environment()
  # Integer property values with bin widths that are exact in binary, so that
  # floating-point ties at bin edges cannot decide the result.
  resources <- list(PropertyIndices.idx = c(property_header, property_row("p", 0:19)))
  x <- list(nine = 0:8, skewed = c(0, 0, 0, 0, 0, 1, 1, 2, 3, 8))
  fasta <- c(">nine", "ARNDCQEGH", ">skewed", "AAAAARRNDH", ">flat", "AAAA")
  entropy <- function(x, k) {
    width <- diff(range(x)) / k
    share <- table(floor((x - min(x)) / width)) / length(x)  # the maximum falls in its own extra bin
    -sum(share * log2(share))
  }
  bins <- c(1, 2, 4, 8)
  tags <- c(paste0("p_NO_PRT_MI", bins), "p_NO_PRT_TI4", "p_NO_PRT_SI4", "p_NO_PRT_MI5", "p_NO_PRT_MI")
  run <- function(intervals) {
    native_batch(env, fasta, list(a = tags), resources = resources,
                 parameters = native_parameter_file(c(intervals = intervals, decimalNumbers = "6")))$tables$a
  }
  five <- run("5")
  for (id in names(x)) {
    n <- length(x[[id]])
    expected <- c(vapply(bins, function(k) entropy(x[[id]], k), numeric(1)),
                  n * entropy(x[[id]], 4), entropy(x[[id]], 4) / log2(n))
    expect_equal(unname(native_numbers(five, id))[1:6], expected, tolerance = 1e-5, info = id)
  }
  # With one bin the textbook k-bin formula would give 0.
  expect_gt(native_numbers(five, "nine")[["p_NO_PRT_MI1"]], 0.5)
  expect_equal(unname(native_numbers(five, "flat")), rep(0, 8))
  # `intervals` matters only for a bare MI, which the package refuses.
  eight <- run("8")
  expect_identical(colnames(five)[[8L]], "p_NO_PRT_MI5")
  expect_identical(colnames(eight)[[8L]], "p_NO_PRT_MI8")
  expect_identical(five[, 1:7], eight[, 1:7])
  expect_identical(five[, 8L], five[, 7L])
})

test_that("malformed bin suffixes are renamed, zeroed or hang the engine; the package rejects them", {
  env <- native_contract_environment()
  out <- native_batch(env, context_fasta, list(zero = "Mw_NO_PRT_MI0", padded = "Mw_NO_PRT_MI050", text = "Mw_NO_PRT_MIx"))
  expect_identical(vapply(out$tables, colnames, character(1), USE.NAMES = FALSE),
                   c("Mw_NO_PRT_MI0", "Mw_NO_PRT_MI50", "Mw_NO_PRT_MIx50"))
  expect_identical(unname(out$tables$text[, 1L]), c("0.000", "0.000"))
  # A negative count never terminates: a runner needs a real time limit.
  ws <- native_workspace(env, fasta = context_fasta, idl = "Mw_NO_PRT_MI-5")
  on.exit(unlink(ws$root, recursive = TRUE), add = TRUE)
  expect_true(native_exec(ws, native_idl_args(ws), timeout = 10)$timeout)
  for (suffix in c("0", "050", "x", "-5")) {
    expect_error(pdc_parse_tag(paste0("Mw_NO_PRT_MI", suffix)), class = "protdcal_error", info = suffix)
  }
})

test_that("modifier tags carry their own parameter and match independent models", {
  env <- native_contract_environment()
  sequence <- strsplit(context_fasta[[2L]], "")[[1L]]
  x <- unname(residue_mass[sequence])
  # Each residue occurs once in alpha, so its group's N1 is its modified value.
  tags <- lapply(stats::setNames(names(modifier_models), names(modifier_models)),
                 function(id) unname(paste("Mw", id, residue_groups[sequence], "N1", sep = "_")))
  precise <- native_parameter_file(c(decimalNumbers = "8"))
  out <- native_batch(env, context_fasta, tags, parameters = precise)
  expect_length(out$stderr, 0L)
  for (id in names(tags)) {
    expect_identical(colnames(out$tables[[id]]), tags[[id]], info = id)
    expect_equal(unname(native_numbers(out$tables[[id]], "alpha")), modifier_models[[id]](x), tolerance = 1e-6, info = id)
  }
  # Mixed modifiers in one IDL do not influence each other.
  mixed <- vapply(tags, `[[`, character(1), 1L, USE.NAMES = FALSE)
  together <- native_batch(env, context_fasta, list(a = mixed), parameters = precise)$tables$a
  expect_identical(unname(together["alpha", ]),
                   vapply(out$tables, function(t) t[["alpha", 1L]], character(1), USE.NAMES = FALSE))
})

test_that("wrong modifier parameters are dropped or produce a column of zeros", {
  env <- native_contract_environment()
  dropped <- c("AC", "GR", "KH", "GV2", "AC2.5", "ZZ")
  zeroed <- c("ES2", "IB2", "NO3", "AC05", "KH0")
  tag <- function(id) paste0("Mw_", id, "_PRT_N1")
  ids <- c(dropped, zeroed, "GR0")
  out <- native_batch(env, context_fasta, stats::setNames(as.list(tag(ids)), ids))
  expect_identical(out$result$status, 0L)
  for (id in dropped) expect_null(out$tables[[id]], info = id)
  for (id in zeroed) expect_identical(unname(out$tables[[id]][, tag(id)]), c("0.000", "0.000"), info = id)
  expect_identical(unname(out$tables$GR0[, 1L]), c("-9999", "-9999"))
  for (id in ids) expect_error(pdc_parse_tag(tag(id)), class = "protdcal_error", info = id)
})

test_that("an undefined index overwrites the modifier of the tag before it", {
  env <- native_contract_environment()
  out <- native_batch(env, context_fasta, list(
    es_no = c("Mw_ES_ALA_N1", "Vm_NO_PRT_N1"), ac_no = c("Mw_AC2_ALA_N1", "Vm_NO_PRT_N1"),
    kh_no = c("Mw_KH2_ALA_N1", "Vm_NO_PRT_N1"), ib_no = c("Mw_IB_ALA_N1", "Vm_NO_PRT_N1"),
    no_es = c("Mw_NO_ALA_N1", "Vm_ES_PRT_N1"), no_ac = c("Mw_NO_ALA_N1", "Vm_AC2_PRT_N1"),
    group = c("Mw_ES_ALA_N1", "Mw_NO_XXX_N1"), invariant = c("Mw_ES_ALA_N1", "Mw_NO_PRT_ZZ"),
    modifier = c("Mw_ES_ALA_N1", "Mw_ZZ_PRT_N1")))
  got <- function(name) stats::setNames(out$tables[[name]]["alpha", ], colnames(out$tables[[name]]))
  for (name in c("es_no", "ac_no", "kh_no", "ib_no")) expect_identical(got(name), c(Mw_NO_ALA_N1 = "71.000"), info = name)
  # It is not specific to ES -> NO: a plain NO column can become ES...
  expect_identical(got("no_es"), c(Mw_ES_ALA_N1 = "46.290"))
  # ...or a parameterized modifier whose parameter is lost, giving zeros.
  expect_identical(got("no_ac"), c(Mw_AC2_ALA_N1 = "0.000"))
  # Unknown groups, invariants and modifiers do not trigger it.
  for (name in c("group", "invariant", "modifier")) expect_identical(got(name), c(Mw_ES_ALA_N1 = "46.290"), info = name)
})

test_that("short proteins break modifiers differently in IDL and project mode", {
  env <- native_contract_environment()
  fasta <- c(">L20", context_fasta[[2L]], ">L4", "ACDC", ">L2", "AC", ">L1", "A")
  idl <- native_batch(env, fasta, list(kh = c("Mw_KH3_PRT_N1", "Mw_NO_PRT_N1"),
                                       bins = c("Mw_KH3_PRT_N1", "Mw_KH3_PRT_MI5", "Mw_NO_PRT_N1"),
                                       ib = c("Mw_IB_PRT_N1", "Mw_NO_PRT_N1"),
                                       ac = c("Mw_AC2_PRT_N1", "Mw_ES_PRT_N1")))
  project <- native_batch(env, fasta, projects = list(kh = list(options = "3,0,0,2,fasta,true")))
  # KH<m> on a protein shorter than m: IDL gives 0, a project gives the UNMODIFIED
  # sum under the KH3 label. Replay is not equivalent there.
  expect_identical(unname(idl$tables$kh[c("L2", "L1"), "Mw_KH3_PRT_N1"]), c("0.000", "0.000"))
  expect_identical(unname(project$tables$kh[c("L2", "L1"), "Mw_KH3_PRT_N1"]), c("174.000", "71.000"))
  expect_identical(project$tables$kh[c("L20", "L4"), "Mw_KH3_PRT_N1"], idl$tables$kh[c("L20", "L4"), "Mw_KH3_PRT_N1"])
  # With an information-content column the failed cell is omitted: later values shift left.
  expect_identical(idl$tables$bins, "ragged")
  expect_true("L2\t0.000\t174.000" %in% idl$lines$bins)
  # IB loses two-residue proteins entirely; single residues give 0.
  expect_identical(rownames(idl$tables$ib), c("L20", "L4", "L1"))
  expect_true(any(grepl("IndexOutOfBoundsException", idl$stderr, fixed = TRUE)))
  # AC leaves residues without a neighbour unchanged; ES sums cancel over the protein.
  expect_identical(unname(idl$tables$ac["L2", ]), c("174.000", "174.000"))
})

test_that("project headers replay byte-identically as IDL for every modifier", {
  env <- native_contract_environment()
  spec <- function(id) list(indices = c("Mw", "HP", "Gw(U)", "Gs(U)", "Xi"), groups = c("PRT", "ALA", "ARM"),
                            invariants = pdc_catalog("invariant")$id, parameters = "4.0,8.0,5.0,9.4,3.0,20,2,3",
                            options = sprintf("4,0,0,%d,fasta,true", id))
  projects <- lapply(stats::setNames(-1:4, paste0("w", 0:5)), spec)
  original <- native_batch(env, context_fasta, projects = projects)
  expect_length(original$stderr, 0L)
  # Only precision (and the zero policies, equal here) must be carried in parameter.cfg.
  replay <- native_batch(env, context_fasta, lapply(original$tables, colnames),
                         parameters = native_parameter_file(c(decimalNumbers = "4")))
  expect_length(replay$stderr, 0L)
  for (name in names(projects)) expect_identical(replay$tables[[name]], original$tables[[name]], info = name)
  # Residue groups lose the non-norm invariants only while the index is constant per residue.
  expect_false("Mw_NO_ALA_Ar" %in% colnames(original$tables$w0))
  expect_true("Mw_ES_ALA_Ar" %in% colnames(original$tables$w5))
  # Such a tag is dropped from an IDL without any message.
  silent <- native_batch(env, context_fasta, list(a = c("Mw_NO_ALA_Ar", "Mw_NO_ALA_N1")))
  expect_length(silent$stderr, 0L)
  expect_identical(colnames(silent$tables$a), "Mw_NO_ALA_N1")
  # The same labels with other settings give other numbers: tags alone are not enough.
  other <- native_batch(env, context_fasta, lapply(original$tables["w0"], colnames),
                        parameters = native_parameter_file(c(decimalNumbers = "4", geometricMeanOption = "2",
                                                             armonicMeanOption = "2")))
  expect_identical(colnames(other$tables$w0), colnames(original$tables$w0))
  expect_false(identical(other$tables$w0, original$tables$w0))
})

test_that("custom properties and position-range groups work, but labels do not identify their content", {
  env <- native_contract_environment()
  resources <- function(values, end = 4, extra = NULL) {
    list(groups.gdm = c("RangeGroup MYG", "", paste("2 0", end, "0"), "7 0 7 0", "END Group",
                        "RangeGroup FAR", "", "25 0 30 0", "END Group", "FINISH"),
         PropertyIndices.idx = c(property_header, property_row("myP", values), extra))
  }
  tags <- c("myP_NO_PRT_N1", "Mw_NO_MYG_N1", "Mw_ES_MYG_N1", "Mw_NO_FAR_N1")
  run <- function(...) native_batch(env, context_fasta, list(a = tags), resources = resources(...))
  first <- run(1:20)
  expect_length(first$stderr, 0L)
  x <- unname(residue_mass[strsplit(context_fasta[[2L]], "")[[1L]]])
  # Groups are chain positions: residues 2-4 and 7 of alpha; out of range is the sentinel.
  expect_equal(unname(native_numbers(first$tables$a, "alpha")),
               c(sum(1:20), sum(x[c(2:4, 7)]), sum(modifier_models$ES(x)[c(2:4, 7)]), -9999), tolerance = 1e-5)
  # Identical labels, different resource content, different numbers, no diagnostic.
  second <- run(rep(2, 20), end = 3)
  expect_length(second$stderr, 0L)
  expect_identical(colnames(second$tables$a), colnames(first$tables$a))
  expect_equal(unname(native_numbers(second$tables$a, "alpha"))[1:2], c(40, sum(x[c(2:3, 7)])))
  # Built-in names win silently over a custom property; the first duplicate wins.
  shadowing <- resources(1:20, extra = c(property_row("Mw", rep(1, 20)), property_row("myP", rep(1, 20))))
  shadow <- native_batch(env, context_fasta, list(a = c("Mw_NO_PRT_N1", "myP_NO_PRT_N1")), resources = shadowing)
  expect_identical(unname(shadow$tables$a["alpha", ]), c("2,375.000", "210.000"))
  # A table property (HP, or Fuk, an index the JAR defines) may instead be replaced by a custom
  # property of the same name, depending on the other custom properties,
  # again without a message (D023): a custom HP replaces HP, but not when a
  # custom Fuk is defined too, which then replaces Fuk.
  pair <- c("HP_NO_PRT_N1", "Fuk_NO_PRT_N1")
  stock <- native_batch(env, context_fasta, list(a = pair), resources = resources(1:20))
  expect_identical(unname(stock$tables$a["alpha", ]), c("-9.800", "18.362"))
  hp <- native_batch(env, context_fasta, list(a = pair), resources = resources(1:20, extra = property_row("HP", rep(1, 20))))
  expect_identical(unname(hp$tables$a["alpha", ]), c("20.000", "18.362"))
  both <- native_batch(env, context_fasta, list(a = pair),
                       resources = resources(1:20, extra = c(property_row("HP", rep(1, 20)), property_row("Fuk", rep(1, 20)))))
  expect_length(both$stderr, 0L)
  expect_identical(unname(both$tables$a["alpha", ]), c("-9.800", "20.000"))
  # Projects need a `user-defined:` section, and then replay exactly with the same resources.
  project <- list(user_defined = "myP", groups = c("PRT", "MYG"), invariants = c("N1", "Ar"))
  original <- native_batch(env, context_fasta, projects = list(a = project), resources = resources(1:20))
  labels <- colnames(original$tables$a)
  expect_identical(labels[5:8], c("myP_NO_PRT_N1", "myP_NO_PRT_Ar", "myP_NO_MYG_N1", "myP_NO_MYG_Ar"))
  replay <- native_batch(env, context_fasta, list(a = labels), resources = resources(1:20))
  expect_identical(replay$tables, original$tables)
  # With the stock resources the custom columns disappear.
  stock <- native_batch(env, context_fasta, list(a = labels))
  expect_identical(colnames(stock$tables$a), c("Mw_NO_PRT_N1", "Mw_NO_PRT_Ar"))
})

test_that("malformed resource files and names fail in ways a caller must pre-empt", {
  env <- native_contract_environment()
  good <- c(property_header, property_row("myP", 1:20))
  run <- function(properties, idl = c("myP_NO_PRT_N1", "Mw_NO_PRT_N1")) {
    native_batch(env, context_fasta, list(a = idl), resources = list(PropertyIndices.idx = properties))
  }
  # Column headings are ignored: values are positional.
  expect_identical(run(sub("ALA ARG", "ARG ALA", good))$tables, run(good)$tables)
  # The first line is always skipped as a heading.
  expect_identical(colnames(run(good[2L])$tables$a), "Mw_NO_PRT_N1")
  # A trailing blank line or non-numeric value aborts even built-in descriptors.
  expect_null(run(c(good, ""))$tables$a)
  expect_null(run(sub("myP 1 ", "myP x ", good))$tables$a)
  # Missing values become zeros plus ERROR lines (alanine is 1, arginine 2, asparagine 3).
  short <- run(c(property_header, "myP 1 2 3"))
  expect_true(any(grepl("Calculating the Properties-Based Indeces myP", short$stderr, fixed = TRUE)))
  # Underscores in custom names cannot be expressed as tags.
  expect_null(run(c(property_header, property_row("my_P", 1:20)), "my_P_NO_PRT_N1")$tables$a)
  # groups.gdm must end with FINISH: without it a project produces nothing.
  group <- c("RangeGroup MYG", "", "2 0 4 0", "END Group")
  project <- function(lines) native_batch(env, context_fasta, projects = list(p = list()), resources = list(groups.gdm = lines))
  unterminated <- project(group)
  expect_null(unterminated$tables$p)
  expect_true(any(grepl("NullPointerException", unterminated$stderr, fixed = TRUE)))
  expect_false(is.null(project(c(group, "FINISH"))$tables$p))
})
