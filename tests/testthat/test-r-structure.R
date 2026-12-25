# Structure input of the R engine: PDB reading, secondary-structure groups,
# torsion angles. fixtures/1UBQ.pdb is PDB entry 1UBQ (public domain). The
# last test compares with ProtDCal 4.0 on its example structures when the JAR
# and its distribution are available locally.

ubq <- function() testthat::test_path("fixtures", "1UBQ.pdb")

# 1UBQ with another chain identifier (or blank) in ATOM and HELIX/SHEET/TURN records.
ubq_chain <- function(chain) {
  lines <- readLines(ubq())
  atom <- startsWith(lines, "ATOM  ")
  substr(lines[atom], 22, 22) <- chain
  helix <- startsWith(lines, "HELIX ")
  substr(lines[helix], 20, 20) <- chain
  substr(lines[helix], 32, 32) <- chain
  sheet <- startsWith(lines, "SHEET ")
  substr(lines[sheet], 22, 22) <- chain
  substr(lines[sheet], 33, 33) <- chain
  turn <- startsWith(lines, "TURN  ")
  substr(lines[turn], 20, 20) <- chain
  substr(lines[turn], 31, 31) <- chain
  path <- file.path(tempfile(), paste0("1UBQ_", if (chain == " ") "blank" else chain, ".pdb"))
  dir.create(dirname(path))
  writeLines(lines, path)
  path
}

test_that("PDB files are read: residues, chains, backbone and secondary-structure records", {
  p <- pdc_read_pdb(ubq())
  expect_s3_class(p, "pdc_proteins")
  expect_identical(names(p), "1UBQ.pdb")
  x <- p[[1L]]
  expect_identical(paste(x$residues, collapse = ""),
                   "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG")
  expect_true(all(x$chain == "A"))
  expect_identical(dim(x$structure$backbone$CA), c(76L, 3L))
  expect_false(anyNA(unlist(x$structure$backbone)))
  # HETATM records (58 waters) are ignored; 2 HELIX, 5 SHEET, 9 TURN records.
  expect_identical(nrow(x$structure$atoms), 602L)
  expect_identical(as.vector(table(x$structure$secondary$type)[c("H", "E", "T")]), c(2L, 5L, 9L))
  # Directories and PDB paths are accepted by pdc_calculate().
  expect_identical(pdc_calculate(dirname(ubq()), "Mw_NO_PRT_N1")$id, "1UBQ.pdb")
  expect_error(pdc_read_pdb(tempfile(fileext = ".pdb")), class = "protdcal_file_error")
  bad <- tempfile(fileext = ".pdb")
  writeLines(sub("^(ATOM  .{11})MET", "\\1MSE", readLines(ubq())), bad)
  expect_error(pdc_read_pdb(bad), "MSE", class = "protdcal_invalid_structure")
  expect_error(pdc_calculate(c(a = "ACD"), "Phi_NO_PRT_N1"), "structure", class = "protdcal_input_error")
  expect_error(pdc_calculate(c(a = "ACD"), "Mw_NO_HEX_N1"), "structure", class = "protdcal_input_error")
})

test_that("alternate locations: one conformer per residue, the first listed in it", {
  lines <- readLines(ubq())
  # Leu 8: N, C and O without a location, CA and side chain in A and B (as in
  # PDB entry 1GPP); Thr 9: every atom in B, then in A.
  shift <- function(x, d) {
    substr(x, 31L, 38L) <- sprintf("%8.3f", as.numeric(substr(x, 31L, 38L)) + d)
    x
  }
  alt <- function(x, a) {
    substr(x, 17L, 17L) <- a
    x
  }
  leu <- grep("^ATOM .{8}(CA |CB |CG |CD1|CD2) LEU A   8", lines)
  thr <- grep("^ATOM .{12}THR A   9", lines)
  out <- lines
  out[leu] <- alt(out[leu], "A")
  out[thr] <- alt(shift(out[thr], 0.5), "B")
  out <- append(out, alt(shift(lines[leu], 1), "B"), after = max(leu))
  thr <- thr + length(leu)
  out <- append(out, alt(lines[thr - length(leu)], "A"), after = max(thr))
  path <- tempfile(fileext = ".pdb")
  writeLines(out, path)
  x <- pdc_read_pdb(path)[[1L]]
  y <- pdc_read_pdb(ubq())[[1L]]
  expect_false(anyNA(unlist(x$structure$backbone)))
  expect_identical(nrow(x$structure$atoms), nrow(y$structure$atoms))
  expect_equal(x$structure$backbone$CA[8L, ], y$structure$backbone$CA[8L, ])
  expect_equal(x$structure$backbone$CA[9L, 1L], y$structure$backbone$CA[9L, 1L] + 0.5)
  expect_equal(pdc_calculate(path, "DGLJ_NO_PRT_Ar")$DGLJ_NO_PRT_Ar,
               pdc_calculate(ubq(), "DGLJ_NO_PRT_Ar")$DGLJ_NO_PRT_Ar, tolerance = 0.05)
})

test_that("secondary-structure groups count each residue once, whatever the chain (D032-D034)", {
  one <- list(one = stats::setNames(rep(1, 20), pdc_aa1))
  tags <- paste0("one_NO_", c("PRT", "HEX", "SHT", "TRN", "RCL"), "_N1")
  count <- function(path) unlist(pdc_calculate(path, tags, properties = one)[, -1L], use.names = FALSE)
  # JAR: 76 16 33 36 8: overlapping turns count once per record (D034).
  expect_identical(count(ubq()), c(76, 16, 33, 30, 8))
  # JAR, blank chain: no record matches, 76 -9999 -9999 -9999 76 (D033).
  expect_identical(count(ubq_chain(" ")), c(76, 16, 33, 30, 8))
  # JAR, chain B: residues counted twice in PRT, 152 16 33 36 8 (D032).
  chain_b <- ubq_chain("B")
  expect_identical(count(chain_b), c(76, 16, 33, 30, 8))
  expect_identical(pdc_calculate(chain_b, "Mw_NO_PRT_K")$Mw_NO_PRT_K, pdc_calculate(ubq(), "Mw_NO_PRT_K")$Mw_NO_PRT_K)
})

test_that("torsion angles and their classes", {
  x <- pdc_calculate(ubq(), c("Phi_NO_PRT_N1", "Psi_NO_PRT_N1", "Phi_NO_PRT_MX", "wPhiH(None)_NO_PRT_N1",
                              "wPhiS(None)_NO_PRT_N1", "wPhiI(None)_NO_PRT_N1", "wPsiH(None)_NO_PRT_N1",
                              "wPsiS(None)_NO_PRT_N1", "wPsiI(None)_NO_PRT_N1"))
  # JAR values (raw precision) and class counts: every residue but the
  # terminal one (angle 0) is in exactly one class.
  expect_equal(x$Phi_NO_PRT_N1, -5353.29, tolerance = 1e-6)
  expect_equal(x$Phi_NO_PRT_MX, 174.1601, tolerance = 1e-6)
  expect_identical(x[["wPhiH(None)_NO_PRT_N1"]] + x[["wPhiS(None)_NO_PRT_N1"]] + x[["wPhiI(None)_NO_PRT_N1"]], 75)
  expect_identical(x[["wPsiH(None)_NO_PRT_N1"]] + x[["wPsiS(None)_NO_PRT_N1"]] + x[["wPsiI(None)_NO_PRT_N1"]], 75)
  expect_identical(x[["wPhiH(None)_NO_PRT_N1"]], 31)
  expect_identical(x[["wPsiS(None)_NO_PRT_N1"]], 33)
  # Missing backbone atoms (N of residue 10, C of residue 30): phi of 10, 30,
  # 31 and psi of 9, 10, 30 have no class. JAR: 29 27 16 and 16 33 23 (D035).
  lines <- readLines(ubq())
  atom <- startsWith(lines, "ATOM  ")
  resno <- suppressWarnings(as.integer(substr(lines, 23, 26)))
  drop <- atom & ((substr(lines, 13, 16) == " N  " & resno == 10L) | (substr(lines, 13, 16) == " C  " & resno == 30L))
  damaged <- file.path(tempfile(), "1UBQ_missing.pdb")
  dir.create(dirname(damaged))
  writeLines(lines[!drop], damaged)
  classes <- paste0(c("wPhiH", "wPhiS", "wPhiI", "wPsiH", "wPsiS", "wPsiI"), "(None)_NO_PRT_N1")
  expect_identical(unname(unlist(pdc_calculate(damaged, classes)[1, classes])), c(29, 27, 16, 16, 33, 23))
  # Cis and trans arrangements.
  dihedral <- function(p4) unname(pdc_pdb_dihedral(rbind(c(1, 0, 0)), rbind(c(0, 0, 0)), rbind(c(0, 1, 0)), rbind(p4)))
  expect_equal(dihedral(c(1, 1, 0)), 0)
  expect_equal(abs(dihedral(c(-1, 1, 0))), 180)
  expect_equal(abs(dihedral(c(0, 1, 1))), 90)
  # Weights: product over the two residues that define the angle (JAR, 1BNI).
  w <- pdc_calculate(ubq(), c("wPhiH(Mw)_NO_PRT_N1", "wPsiS(Mw)_NO_PRT_N1"))
  q <- pdc_read_pdb(ubq())[[1L]]
  q$cache <- new.env()
  ctx <- pdc_context()
  mw <- unname(pdc_property_table("Mw", ctx)[q$residues])
  expect_equal(w[["wPhiH(Mw)_NO_PRT_N1"]], sum(pdc_angle_class(q, "wPhiH") * mw * c(0, mw[-76])))
  expect_equal(w[["wPsiS(Mw)_NO_PRT_N1"]], sum(pdc_angle_class(q, "wPsiS") * mw * c(mw[-1], 0)))
})

test_that("values equal ProtDCal 4.0 on its example structures where no correction applies", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  dir <- file.path(testthat::test_path(), "..", "..", "ProtDCal_v4.5", "Datasets", "Pdb_Protein_Format")
  skip_if_not(dir.exists(dir), "ProtDCal example structures not available")
  # Chain A or blank only (4.0 doubles other chains, D032); no S or K (D016,
  # D017). Undefined values are NA here and -9999 in 4.0 (D026). Secondary-
  # structure groups are left out where 4.0 ignores the records of a blank
  # chain (D033) or counts residues of overlapping records twice (D034).
  # G of an all-zero group (Gw(U), W(U)) is NA here and 0 in 4.0 (D003); the
  # sign of G is the majority's here and the product's in 4.0 (D024).
  files <- file.path(dir, c("1BNI_A.pdb", "1CSP.pdb", "1E0L_W30.pdb", "1FNF_9.pdb", "1N88.pdb", "1RFA.pdb", "1RIS.pdb", "1SHG.pdb", "1UBQ.pdb"))
  g <- expand.grid(inv = c("N1", "Ar", "MX", "V", "Q2", "G"), grp = c("PRT", "NPR", "HEX", "SHT", "RCL"),
                   mod = c("NO", "AC2", "ES"), idx = c("Mw", "Gw(U)", "W(U)", "ISA", "Phi", "Psi", "wPhiH(HP)", "wPsiS(Mw)", "wPsiI(None)"),
                   stringsAsFactors = FALSE)
  keep <- !(g$mod != "NO" & (startsWith(g$idx, "w")))  # 4.0 loses the protein for contact-type indices with a modifier
  tags <- paste(g$idx, g$mod, g$grp, g$inv, sep = "_")[keep]
  for (f in files) {
    jar <- oracle_idl(list(a = tags), pdb = f)$tables$a
    r <- pdc_calculate(f, tags)
    m <- unlist(r[1, -1L])
    j <- jar[1, names(m)]
    rel <- abs(m - j) / pmax(1, abs(j))
    rel[is.na(m) & j == -9999] <- 0
    rel[is.na(m) & j == 0 & endsWith(names(m), "_G")] <- 0
    flip <- endsWith(names(m), "_G") & !is.na(m) & abs(abs(m) - abs(j)) <= 1e-9 * pmax(1, abs(j))
    rel[flip] <- 0
    protein <- pdc_read_pdb(f)[[1L]]
    records <- protein$structure$secondary
    skip <- c(HEX = "H", SHT = "E", RCL = "")
    overlap <- vapply(skip, function(t) anyDuplicated(unlist(Map(seq.int, records$from[records$type == t],
                                                                    records$to[records$type == t]))) > 0, logical(1))
    skip <- names(skip)[overlap | protein$chain[[1L]] == " "]
    if ("HEX" %in% skip || "SHT" %in% skip) skip <- c(skip, "RCL")
    compared <- !vapply(strsplit(names(m), "_"), `[`, "", 3L) %in% skip
    expect_identical(names(m)[compared & !(rel <= 1e-9)], character(), info = basename(f))
    expect_gt(sum(compared), 100)
  }
})
