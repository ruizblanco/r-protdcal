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

test_that("secondary-structure groups follow ProtDCal 4.0 in legacy mode (D033, D034)", {
  one <- list(one = stats::setNames(rep(1, 20), pdc_aa1))
  tags <- paste0("one_NO_", c("PRT", "HEX", "SHT", "TRN", "RCL"), "_N1")
  count <- function(path, mode, corrections = NULL) {
    unlist(pdc_calculate(path, tags, mode = mode, corrections = corrections, properties = one)[, -1L], use.names = FALSE)
  }
  # JAR: 76 16 33 36 8 (turns overlap and count once per record).
  expect_identical(count(ubq(), "legacy"), c(76, 16, 33, 36, 8))
  expect_identical(count(ubq(), "corrected"), c(76, 16, 33, 30, 8))
  # JAR, blank chain: no record matches.
  blank <- ubq_chain(" ")
  expect_identical(count(blank, "legacy"), c(76, -9999, -9999, -9999, 76))
  expect_identical(count(blank, "corrected"), c(76, 16, 33, 30, 8))
  # JAR, chain B: residues counted twice in PRT (D032), not in the secondary structure.
  chain_b <- ubq_chain("B")
  expect_identical(count(chain_b, "legacy"), c(152, 16, 33, 36, 8))
  expect_identical(count(chain_b, "corrected"), c(76, 16, 33, 30, 8))
  expect_identical(pdc_calculate(chain_b, "Mw_NO_PRT_K", mode = "legacy")$Mw_NO_PRT_K, 10781.85, tolerance = 1e-6)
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
  # Cis and trans arrangements.
  dihedral <- function(p4) unname(pdc_pdb_dihedral(rbind(c(1, 0, 0)), rbind(c(0, 0, 0)), rbind(c(0, 1, 0)), rbind(p4)))
  expect_equal(dihedral(c(1, 1, 0)), 0)
  expect_equal(abs(dihedral(c(-1, 1, 0))), 180)
  expect_equal(abs(dihedral(c(0, 1, 1))), 90)
  # Weights: product over the two residues that define the angle (JAR, 1BNI).
  w <- pdc_calculate(ubq(), c("wPhiH(Mw)_NO_PRT_N1", "wPsiS(Mw)_NO_PRT_N1"))
  q <- pdc_read_pdb(ubq())[[1L]]
  q$cache <- new.env()
  ctx <- pdc_context("corrected", NULL, list(), list(), list())
  mw <- unname(pdc_property_table("Mw", ctx)[q$residues])
  expect_equal(w[["wPhiH(Mw)_NO_PRT_N1"]], sum(pdc_angle_class(q, "wPhiH") * mw * c(0, mw[-76])))
  expect_equal(w[["wPsiS(Mw)_NO_PRT_N1"]], sum(pdc_angle_class(q, "wPsiS") * mw * c(mw[-1], 0)))
})

test_that("legacy values equal ProtDCal 4.0 on its example structures", {
  skip_if_not(oracle_available(), "ProtDCal JAR not configured")
  dir <- file.path(testthat::test_path(), "..", "..", "ProtDCal_v4_Cluster", "ProtDCal_v4_Cluster", "Datasets", "Pdb_Protein_Format")
  skip_if_not(dir.exists(dir), "ProtDCal example structures not available")
  # Chain A or blank only: chains with other identifiers are doubled by 4.0
  # (D032) and reproduced only in part.
  files <- file.path(dir, c("1BNI_A.pdb", "1CSP.pdb", "1E0L_W30.pdb", "1FNF_9.pdb", "1N88.pdb", "1RFA.pdb", "1RIS.pdb", "1SHG.pdb", "1UBQ.pdb"))
  g <- expand.grid(inv = c("N1", "Ar", "MX", "V", "S", "G"), grp = c("PRT", "NPR", "HEX", "SHT", "TRN", "RCL"),
                   mod = c("NO", "AC2", "ES"), idx = c("Mw", "Gw(U)", "W(U)", "SIK", "Phi", "Psi", "wPhiH(HP)", "wPsiS(Mw)", "wPsiI(None)"),
                   stringsAsFactors = FALSE)
  keep <- !(g$mod != "NO" & (startsWith(g$idx, "w")))  # 4.0 loses the protein for contact-type indices with a modifier
  tags <- paste(g$idx, g$mod, g$grp, g$inv, sep = "_")[keep]
  for (f in files) {
    jar <- oracle_idl(list(a = tags), pdb = f)$tables$a
    r <- pdc_calculate(f, tags, mode = "legacy")
    m <- unlist(r[1, -1L])
    rel <- abs(m - jar[1, names(m)]) / pmax(1, abs(jar[1, names(m)]))
    bad <- names(m)[rel > 1e-9]
    # Near-constant groups make S sensitive to the last bits (1N88: SIK on a residue type).
    expect_identical(bad[!grepl("_S$", bad)], character(), info = basename(f))
  }
})
