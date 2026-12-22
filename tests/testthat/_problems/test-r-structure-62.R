# Extracted from test-r-structure.R:62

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
one <- list(one = stats::setNames(rep(1, 20), pdc_aa1))
tags <- paste0("one_NO_", c("PRT", "HEX", "SHT", "TRN", "RCL"), "_N1")
count <- function(path) unlist(pdc_calculate(path, tags, properties = one)[, -1L], use.names = FALSE)
expect_identical(count(ubq()), c(76, 16, 33, 30, 8))
expect_identical(count(ubq_chain(" ")), c(76, 16, 33, 30, 8))
chain_b <- ubq_chain("B")
expect_identical(count(chain_b), c(76, 16, 33, 30, 8))
expect_identical(pdc_calculate(chain_b, "Mw_NO_PRT_K"), pdc_calculate(ubq(), "Mw_NO_PRT_K"), ignore_attr = TRUE)
