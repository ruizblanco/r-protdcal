# Extracted from test-r-structure.R:86

# prequel ----------------------------------------------------------------------
ubq <- function() testthat::test_path("fixtures", "1UBQ.pdb")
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

# test -------------------------------------------------------------------------
x <- pdc_calculate(ubq(), c("Phi_NO_PRT_N1", "Psi_NO_PRT_N1", "Phi_NO_PRT_MX", "wPhiH(None)_NO_PRT_N1",
                              "wPhiS(None)_NO_PRT_N1", "wPhiI(None)_NO_PRT_N1", "wPsiH(None)_NO_PRT_N1",
                              "wPsiS(None)_NO_PRT_N1", "wPsiI(None)_NO_PRT_N1"))
expect_equal(x$Phi_NO_PRT_N1, -5353.29, tolerance = 1e-6)
expect_equal(x$Phi_NO_PRT_MX, 174.1601, tolerance = 1e-6)
expect_identical(x[["wPhiH(None)_NO_PRT_N1"]] + x[["wPhiS(None)_NO_PRT_N1"]] + x[["wPhiI(None)_NO_PRT_N1"]], 75)
expect_identical(x[["wPsiH(None)_NO_PRT_N1"]] + x[["wPsiS(None)_NO_PRT_N1"]] + x[["wPsiI(None)_NO_PRT_N1"]], 75)
expect_identical(x[["wPhiH(None)_NO_PRT_N1"]], 31)
expect_identical(x[["wPsiS(None)_NO_PRT_N1"]], 33)
dihedral <- function(p4) unname(pdc_pdb_dihedral(rbind(c(1, 0, 0)), rbind(c(0, 0, 0)), rbind(c(0, 1, 0)), rbind(p4)))
expect_equal(dihedral(c(1, 1, 0)), 0)
expect_equal(abs(dihedral(c(-1, 1, 0))), 180)
expect_equal(abs(dihedral(c(0, 1, 1))), 90)
w <- pdc_calculate(ubq(), c("wPhiH(Mw)_NO_PRT_N1", "wPsiS(Mw)_NO_PRT_N1"))
q <- pdc_read_pdb(ubq())[[1L]]
q$cache <- new.env()
ctx <- pdc_context("corrected", NULL, list(), list(), list())
