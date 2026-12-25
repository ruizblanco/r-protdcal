# Fit the fitted constants of the R engine (inst/constants/r-engine.yml,
# entries marked `fitted`) in the order of docs/FITTING_FEASIBILITY.md,
# section 2, with the decisions D068-D074 of its section 7.
#
# Run from the package root after check-structures.R,
# forcefield-energies.py and decoy-terms.R:
#   Rscript data-raw/fitting/fit-constants.R
# Writes data-raw/fitting/fits/: one CSV per step and constants.csv (the
# values to enter in the constants file). The R engine terms were calculated
# with the fitted constants at 1 and 0 (structures/r-engine-terms.csv); every
# function is linear in its terms, so the fitted constants are applied here.
#
# Steps:
# 1. klj, kel, ktor: regressions through the origin of the force-field
#    energies (Amber ff14SB, forcefield-energies.py) on sum DGLJ, sum DGel and
#    sum DGtor, CD-2 to CD-5 (D073). DGel with both normalizations, the mean
#    of r_i^2 (the R engine) and the square of the mean r_i; the one with the
#    smaller residual error is kept. The printed GROMOS values of annex 6
#    give the comparison (and the fallback).
# 2. knp, kw: eq. 11 of the thesis, DGwat = -DGconf, a regression through the
#    origin of -DGconf on sum DAnp (every residue, D074) and sum DGw, CD-1.
# 3. dgfold_w1-w3: the experimental folding free energies of CD-2 (annex 7)
#    on DGpack and DGconf + DGwat with the constants of steps 1 and 2; the
#    intercept is kept if significant (p < 0.05), dropped otherwise (D071).
#    Leave-one-out and external validation on CD-3 (annex 10).
# 4. ln(kf): the help's model (D069) on CD-4 (annex 3), external CD-5
#    (annex 4), if its energy term is positive.
# 5. dgscr_pack: w1 or w1 / w2 (D070), by the mean RMSD of the model each
#    selects among the decoys of CD-6 and CD-7.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
root <- file.path("data-raw", "fitting")
st <- file.path(root, "structures")
out_dir <- file.path(root, "fits")
dir.create(out_dir, showWarnings = FALSE)
read <- function(...) utils::read.csv(file.path(...), stringsAsFactors = FALSE)
thesis <- function(name) read(root, "thesis", name)
entries <- read(st, "entries.csv")
terms <- read(st, "r-engine-terms.csv")
use <- function(dataset) {
  e <- entries[entries$dataset %in% dataset & entries$fit, ]
  merge(e[, c("dataset", "entry", "file", "length")], terms, by = "file")
}
constants <- list()
keep <- function(name, value, se = NA_real_, note = "") {
  constants[[name]] <<- data.frame(constant = name, value = signif(value, 7), se = signif(se, 3), note = note)
}
through_origin <- function(y, x) {
  f <- stats::lm(y ~ 0 + x)
  s <- summary(f)$coefficients
  data.frame(k = s[1L, 1L], se = s[1L, 2L], r = stats::cor(x, y), rmse = sqrt(mean(stats::residuals(f)^2)),
             n = length(y))
}

# DGel with the square of the mean radius: the R engine's sum times
# <r^2> / <r>^2 of the C-alpha distances to the centroid of each chain.
radius_ratio <- function(file) {
  vapply(file, function(e) {
    ca <- pdc_read_pdb(file.path(st, "chains", paste0(e, ".pdb")))[[1L]]$structure$backbone$CA
    r <- sqrt(colSums((t(ca) - colMeans(ca))^2))
    mean(r^2) / mean(r)^2
  }, 1.0)
}

# 1. klj, kel, ktor -------------------------------------------------------
ff <- read(st, "forcefield-energies.csv")
ff <- ff[!nzchar(ff$error) | is.na(ff$error), ]
base <- merge(unique(use(c("CD-2", "CD-3", "CD-4", "CD-5"))[, setdiff(names(terms), "error")]), ff,
              by = c("file", "residues"))
base$DGel_sqmean <- base$DGel * radius_ratio(base$file)
step1 <- rbind(
  cbind(constant = "klj", target = "Amber ff14SB Lennard-Jones", through_origin(base$lj, base$DGLJ)),
  cbind(constant = "kel", target = "Amber ff14SB Coulomb, mean of r^2", through_origin(base$coulomb, base$DGel)),
  cbind(constant = "kel", target = "Amber ff14SB Coulomb, square of mean r", through_origin(base$coulomb, base$DGel_sqmean)),
  cbind(constant = "ktor", target = "Amber ff14SB backbone torsions (phi, psi)", through_origin(base$torsion_backbone, base$DGtor)),
  cbind(constant = "ktor", target = "Amber ff14SB all torsions", through_origin(base$torsion, base$DGtor)))
a6 <- thesis("annex06-cd2-gromos.csv")
g <- merge(use("CD-2"), a6, by.x = "entry", by.y = "pdb")
g$DGel_sqmean <- g$DGel * radius_ratio(g$file)
step1 <- rbind(step1,
  cbind(constant = "klj", target = "GROMOS96 VdW (annex 6)", through_origin(g$gromos_dGvdw, g$DGLJ)),
  cbind(constant = "kel", target = "GROMOS96 electrostatics (annex 6), mean of r^2", through_origin(g$gromos_dGel, g$DGel)),
  cbind(constant = "kel", target = "GROMOS96 electrostatics (annex 6), square of mean r", through_origin(g$gromos_dGel, g$DGel_sqmean)),
  cbind(constant = "ktor", target = "GROMOS96 torsion (annex 6)", through_origin(g$gromos_dGtor, g$DGtor)))
print(step1, digits = 4)
utils::write.csv(step1, file.path(out_dir, "step1-base-energies.csv"), row.names = FALSE)
# Both normalizations predict the same target, so their residual errors are
# comparable directly.
el_rows <- step1[step1$constant == "kel" & startsWith(step1$target, "Amber"), ]
el <- el_rows[which.min(el_rows$rmse), ]
el_norm <- if (grepl("square of mean", el$target)) "sqmean" else "meansq"
lj <- step1[step1$target == "Amber ff14SB Lennard-Jones", ]
tor <- step1[step1$target == "Amber ff14SB backbone torsions (phi, psi)", ]
keep("klj", lj$k, lj$se, lj$target)
keep("kel", el$k, el$se, el$target)
keep("ktor", tor$k, tor$se, tor$target)
el_of <- function(d) if (el_norm == "sqmean") d$DGel * radius_ratio(d$file) else d$DGel

# 2. knp, kw ------------------------------------------------------------------
cd1 <- use("CD-1")
f2 <- stats::lm(I(-DGconf) ~ 0 + DAnp + DGw, data = cd1)
s2 <- summary(f2)$coefficients
step2 <- data.frame(constant = c("knp", "kw"), k = s2[, 1L], se = s2[, 2L], n = nrow(cd1),
                    r = stats::cor(-cd1$DGconf, stats::fitted(f2)), rmse = sqrt(mean(stats::residuals(f2)^2)))
print(step2, digits = 4)
utils::write.csv(step2, file.path(out_dir, "step2-hydrophobic.csv"), row.names = FALSE)
keep("knp", s2["DAnp", 1L], s2["DAnp", 2L], "CD-1, DGwat = -DGconf")
keep("kw", s2["DGw", 1L], s2["DGw", 2L], "CD-1, DGwat = -DGconf")

k <- function(name) constants[[name]]$value
with_constants <- function(d) {
  d$pack <- k("klj") * d$DGLJ + k("kel") * el_of(d) + k("ktor") * d$DGtor + d$DGHBd
  d$wat <- k("knp") * d$DAnp + k("kw") * d$DGw
  d$conf_wat <- d$DGconf + d$wat
  d
}

# 3. dgfold_w1-w3 -----------------------------------------------------------------
a7 <- thesis("annex07-cd2-stability.csv")
cd2 <- with_constants(merge(use("CD-2"), a7[, c("pdb", "dGf_exp")], by.x = "entry", by.y = "pdb"))
f3 <- stats::lm(dGf_exp ~ pack + conf_wat, data = cd2)
p_intercept <- summary(f3)$coefficients["(Intercept)", 4L]
if (p_intercept >= 0.05) f3 <- stats::lm(dGf_exp ~ 0 + pack + conf_wat, data = cd2)
s3 <- summary(f3)$coefficients
loo <- vapply(seq_len(nrow(cd2)), function(i) stats::predict(stats::update(f3, data = cd2[-i, ]), cd2[i, ]), 1.0)
a10 <- thesis("annex10-cd3-stability-external.csv")
cd3 <- with_constants(merge(use("CD-3"), a10[, c("pdb", "dGf_exp", "outlier")], by.x = "entry", by.y = "pdb"))
cd3$pred <- stats::predict(f3, cd3)
ext <- function(d) c(n = nrow(d), r = stats::cor(d$pred, d$dGf_exp), rmse = sqrt(mean((d$pred - d$dGf_exp)^2)))
step3 <- list(
  coefficients = data.frame(term = rownames(s3), estimate = s3[, 1L], se = s3[, 2L], p = s3[, 4L]),
  statistics = data.frame(
    set = c("CD-2 fit", "CD-2 leave-one-out", "CD-3 external", "CD-3 external, without the thesis's 6 outliers"),
    n = c(nrow(cd2), nrow(cd2), ext(cd3)[["n"]], ext(cd3[!cd3$outlier, ])[["n"]]),
    r = c(stats::cor(stats::fitted(f3), cd2$dGf_exp), stats::cor(loo, cd2$dGf_exp), ext(cd3)[["r"]], ext(cd3[!cd3$outlier, ])[["r"]]),
    rmse = c(sqrt(mean(stats::residuals(f3)^2)), sqrt(mean((loo - cd2$dGf_exp)^2)), ext(cd3)[["rmse"]], ext(cd3[!cd3$outlier, ])[["rmse"]])),
  intercept_p_value = p_intercept)
print(step3, digits = 4)
utils::write.csv(step3$coefficients, file.path(out_dir, "step3-stability-coefficients.csv"), row.names = FALSE)
utils::write.csv(step3$statistics, file.path(out_dir, "step3-stability-validation.csv"), row.names = FALSE)
keep("dgfold_w1", s3["pack", 1L], s3["pack", 2L], "CD-2, experimental folding free energy")
keep("dgfold_w2", s3["conf_wat", 1L], s3["conf_wat", 2L], "CD-2, experimental folding free energy")
keep("dgfold_w3", if ("(Intercept)" %in% rownames(s3)) s3["(Intercept)", 1L] else 0,
     if ("(Intercept)" %in% rownames(s3)) s3["(Intercept)", 2L] else NA_real_,
     sprintf("intercept p = %.3g: %s", p_intercept, if (p_intercept < 0.05) "kept" else "dropped (D071)"))

# 4. ln(kf) ---------------------------------------------------------------------
# Help: ln kf = a1 ln(DGconf + sum DGLJ + sum DGel + sum DGtor) + a2 ln N
# + a3 ln sum_i exp(lnFD_i) + a4; the energy must be positive.
fd_sum <- function(file) {
  files <- file.path(st, "chains", paste0(file, ".pdb"))
  res <- pdc_residues(pdc_calculate(files, "lnFD_NO_PRT_Ar", residues = TRUE))
  s <- tapply(exp(res$lnFD_NO), res$id, sum)
  unname(s[basename(files)])
}
a3 <- thesis("annex03-cd4-folding-rate.csv")
a4 <- thesis("annex04-cd5-folding-rate-external.csv")
cd4 <- with_constants(merge(use("CD-4"), a3[, c("pdb", "lnkf")], by.x = "entry", by.y = "pdb"))
cd5 <- with_constants(merge(use("CD-5"), a4[, c("pdb", "lnkf")], by.x = "entry", by.y = "pdb"))
for (nm in c("cd4", "cd5")) {
  d <- get(nm)
  d$energy <- d$DGconf + k("klj") * d$DGLJ + k("kel") * el_of(d) + k("ktor") * d$DGtor
  d$fd <- fd_sum(d$file)
  assign(nm, d)
}
step4 <- data.frame(set = c("CD-4", "CD-5"), n = c(nrow(cd4), nrow(cd5)),
                    energy_positive = c(sum(cd4$energy > 0), sum(cd5$energy > 0)),
                    energy_median = c(stats::median(cd4$energy), stats::median(cd5$energy)))
print(step4)
utils::write.csv(step4, file.path(out_dir, "step4-folding-rate-energy.csv"), row.names = FALSE)
utils::write.csv(rbind(cbind(set = "CD-4", cd4[, c("entry", "residues", "lnkf", "DGconf", "energy", "fd")]),
                       cbind(set = "CD-5", cd5[, c("entry", "residues", "lnkf", "DGconf", "energy", "fd")])),
                 file.path(out_dir, "step4-folding-rate-terms.csv"), row.names = FALSE)
if (all(cd4$energy > 0)) {
  f4 <- stats::lm(lnkf ~ log(energy) + log(residues) + log(fd), data = cd4)
  s4 <- summary(f4)$coefficients
  keep("lnkf", s4[c(2L, 3L, 4L, 1L), 1L], s4[c(2L, 3L, 4L, 1L), 2L], "CD-4")
} else {
  message("ln(kf): the energy term is not positive for ", sum(cd4$energy <= 0), " of ", nrow(cd4),
          " CD-4 proteins with the fitted constants; the help's model cannot be fitted.")
  # Evidence for the decision, not applied: the same model with a positive
  # energy term, (a) the terms at their unfitted scale (factors 1, as the R
  # engine computed it before the refit), (b) DGconf alone.
  variant <- function(name, e4, e5) {
    d4 <- data.frame(lnkf = cd4$lnkf, e = e4, n = cd4$residues, fd = cd4$fd)
    d5 <- data.frame(lnkf = cd5$lnkf, e = e5, n = cd5$residues, fd = cd5$fd)
    ok4 <- d4$e > 0; ok5 <- d5$e > 0
    f <- stats::lm(lnkf ~ log(e) + log(n) + log(fd), data = d4[ok4, ])
    loo <- vapply(which(ok4), function(i) stats::predict(stats::update(f, data = d4[ok4 & seq_len(nrow(d4)) != i, ]), d4[i, ]), 1.0)
    p5 <- stats::predict(f, d5[ok5, ])
    data.frame(variant = name, n = sum(ok4), a1 = stats::coef(f)[2L], a2 = stats::coef(f)[3L], a3 = stats::coef(f)[4L],
               a4 = stats::coef(f)[1L], r = stats::cor(stats::fitted(f), d4$lnkf[ok4]), r_loo = stats::cor(loo, d4$lnkf[ok4]),
               n_external = sum(ok5), r_external = stats::cor(p5, d5$lnkf[ok5]))
  }
  alt <- rbind(variant("terms at factor 1: DGconf + sum DGLJ + sum DGel + sum DGtor",
                       cd4$DGconf + cd4$DGLJ + el_of(cd4) + cd4$DGtor, cd5$DGconf + cd5$DGLJ + el_of(cd5) + cd5$DGtor),
               variant("DGconf alone", cd4$DGconf, cd5$DGconf))
  print(alt, digits = 4)
  utils::write.csv(alt, file.path(out_dir, "step4-folding-rate-variants.csv"), row.names = FALSE)
}

# 5. dgscr_pack -------------------------------------------------------------------
dec_path <- file.path(st, "decoy-terms.csv")
if (file.exists(dec_path)) {
  dec <- read(dec_path)
  dec <- dec[stats::complete.cases(dec[, c("DAnp", "DGw", "DGLJ", "DGel", "DGtor", "DGHBd", "rmsd")]), ]
  if (el_norm == "sqmean") stop("decoy DGel with the square of the mean radius: add the radius ratio to decoy-terms.R")
  dec$wat <- k("knp") * dec$DAnp + k("kw") * dec$DGw
  dec$pack <- k("klj") * dec$DGLJ + k("kel") * dec$DGel + k("ktor") * dec$DGtor + dec$DGHBd
  choose_model <- function(c) {
    d <- dec[!dec$native, ]
    d$score <- d$wat + c * d$pack
    best <- do.call(rbind, lapply(split(d, paste(d$set, d$protein)), function(x) x[which.min(x$score), ]))
    natives_first <- vapply(split(dec, paste(dec$set, dec$protein)), function(x) {
      s <- x$wat + c * x$pack
      x$native[which.min(s)]
    }, TRUE)
    out <- stats::aggregate(rmsd ~ set, best, mean)
    out$native_ranked_first <- as.vector(tapply(natives_first, sub(" .*", "", names(natives_first)), sum))
    out$proteins <- as.vector(table(best$set))
    out
  }
  cands <- c(w1 = k("dgfold_w1"), w1_over_w2 = k("dgfold_w1") / k("dgfold_w2"))
  step5 <- do.call(rbind, lapply(names(cands), function(n) cbind(candidate = n, value = cands[[n]], choose_model(cands[[n]]))))
  # Lower bounds: the decoy closest to the native, and a random decoy.
  ref <- do.call(rbind, lapply(split(dec[!dec$native, ], dec$set[!dec$native]), function(x)
    data.frame(set = x$set[1L], best_possible = mean(tapply(x$rmsd, x$protein, min)), average_decoy = mean(x$rmsd))))
  print(step5); print(ref)
  utils::write.csv(step5, file.path(out_dir, "step5-decoys.csv"), row.names = FALSE)
  utils::write.csv(ref, file.path(out_dir, "step5-decoys-reference.csv"), row.names = FALSE)
  # D070: the better of the two; w1 / w2 if they are similar (mean RMSD over
  # both sets within 0.1 A).
  m <- tapply(step5$rmsd, step5$candidate, mean)
  choice <- if (abs(m[["w1"]] - m[["w1_over_w2"]]) <= 0.1) "w1_over_w2" else names(which.min(m))
  keep("dgscr_pack", cands[[choice]], NA_real_, paste("decoys:", choice))
}

result <- do.call(rbind, constants)
result$electrostatics <- el_norm
print(result, row.names = FALSE)
utils::write.csv(result, file.path(out_dir, "constants.csv"), row.names = FALSE)
