# Helpers shared by check-structures.R and decoy-terms.R (sourced after
# pkgload::load_all).
#
# The terms that the constants are fitted to must not depend on the constants
# they are fitted to: unit_constants() loads a copy of the constants file in
# which every fitted factor is 1 and every intercept 0. The two definitions
# of the electrostatic normalization (decision D073) differ by the factor
# radius_ratio() = <r^2> / <r>^2 of the C-alpha distances to the centroid, so
# both follow from the engine's DGel and that ratio; engine_el_norm() tells
# which of the two the loaded package uses.

unit_constants <- function() {
  table <- pdc_constants()
  fitted <- table[nzchar(table$fitted), ]
  lines <- readLines(system.file("constants", "r-engine.yml", package = "protdcal"))
  for (k in seq_len(nrow(fitted))) {
    name <- sub("^.*/", "", fitted$constant[k])
    role <- strsplit(fitted$fitted[k], ", ", fixed = TRUE)[[1L]]
    value <- ifelse(role == "factor", 1, 0)
    at <- which(lines == paste0("    ", name, ":"))
    stopifnot(length(at) == 1L, grepl("^      value: ", lines[at + 1L]))
    lines[at + 1L] <- paste0("      value: ", if (length(value) > 1L) paste0("[", paste(value, collapse = ", "), "]") else value)
  }
  path <- tempfile(fileext = ".yml")
  writeLines(lines, path)
  pdc_load_constants(path)
  invisible(path)
}

radius_ratio <- function(ca) {
  r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
  mean(r^2) / mean(r)^2
}

engine_el_norm <- function() {
  path <- system.file("testdata", "1UBQ.pdb", package = "protdcal")
  if (!nzchar(path)) path <- file.path("tests", "testthat", "fixtures", "1UBQ.pdb")
  p <- pdc_read_pdb(path)[[1L]]
  ca <- p$structure$backbone$CA
  d <- as.matrix(stats::dist(ca))
  q <- pdc_residue_properties$ECI[match(p$residues, pdc_aa1)]
  r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
  s <- sum(ifelse(d >= 4, outer(q * r, q * r) / d, 0))
  dgel <- pdc_calculate(path, "DGel_NO_PRT_N1")[["DGel_NO_PRT_N1"]] / pdc_constant("electrostatics", "kel")
  candidates <- c(meansq = -s / (2 * mean(r^2)), sqmean = -s / (2 * mean(r)^2))
  k <- which(abs(candidates - dgel) <= 1e-9 * abs(dgel))
  if (length(k) != 1L) stop("DGel of the package matches neither normalization")
  names(candidates)[k]
}

# DGel under both normalizations, from the engine's value and the ratio.
dgel_both <- function(dgel, ratio, norm) {
  if (norm == "meansq") list(meansq = dgel, sqmean = dgel * ratio) else list(meansq = dgel / ratio, sqmean = dgel)
}
