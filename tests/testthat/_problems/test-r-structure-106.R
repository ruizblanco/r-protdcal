# Extracted from test-r-structure.R:106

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
skip_if_not(oracle_available(), "ProtDCal JAR not configured")
dir <- file.path(testthat::test_path(), "..", "..", "ProtDCal_v4_Cluster", "ProtDCal_v4_Cluster", "Datasets", "Pdb_Protein_Format")
skip_if_not(dir.exists(dir), "ProtDCal example structures not available")
files <- file.path(dir, c("1BNI_A.pdb", "1CSP.pdb", "1E0L_W30.pdb", "1FNF_9.pdb", "1N88.pdb", "1RFA.pdb", "1RIS.pdb", "1SHG.pdb", "1UBQ.pdb"))
g <- expand.grid(inv = c("N1", "Ar", "MX", "V", "S", "G"), grp = c("PRT", "NPR", "HEX", "SHT", "TRN", "RCL"),
                   mod = c("NO", "AC2", "ES"), idx = c("Mw", "Gw(U)", "W(U)", "SIK", "Phi", "Psi", "wPhiH(HP)", "wPsiS(Mw)", "wPsiI(None)"),
                   stringsAsFactors = FALSE)
keep <- !(g$mod != "NO" & (startsWith(g$idx, "w")))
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
