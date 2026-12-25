# Fit the fitted constants of the R engine (inst/constants/r-engine.yml,
# entries marked `fitted`) in the order of docs/FITTING_FEASIBILITY.md,
# section 2, with the decisions D068-D074 of its section 7.
#
# Run from the package root after check-structures.R,
# forcefield-energies.py and decoy-terms.R:
#   Rscript data-raw/fitting/fit-constants.R [electrostatic target]
# The target of kel (D076) is one of
#   screened         the interaction of the charges of non-neighbouring
#                    residues in water, Coulomb plus the generalized Born
#                    response of the solvent (the default);
#   vacuum_nonlocal  the same pairs in vacuum;
#   vacuum           every pair in vacuum.
# Writes data-raw/fitting/fits/<target>/: one CSV per step and constants.csv
# (the values to enter in the constants file). The R engine terms were calculated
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
#    (annex 4), if its energy term is clearly positive (D075): every value
#    above 10 % of the median, so that proteins outside the data are not
#    likely to give a non-positive one. Otherwise the packing terms are
#    scaled by dgfold_w1 in that sum, as in DGfold, with and without DGHBd,
#    and the better of the two by leave-one-out correlation is kept. Models
#    with DGconf alone (linear, logarithmic) are compared with it: one that
#    is not worse would replace it.
# 5. dgscr_pack: w1 or w1 / w2 (D070), by the mean RMSD of the model each
#    selects among the decoys of CD-6 and CD-7.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
args <- commandArgs(TRUE)
el_target <- if (length(args)) args[[1L]] else "screened"
stopifnot(el_target %in% c("screened", "vacuum_nonlocal", "vacuum"))
root <- file.path("data-raw", "fitting")
st <- file.path(root, "structures")
out_dir <- file.path(root, "fits", el_target)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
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

# 1. klj, kel, ktor -------------------------------------------------------
# Structures the force field cannot use: residues without a template (two
# cytochromes whose heme was removed; `error`) and clashes the restrained
# minimization cannot relax (positive Lennard-Jones energy: 1TIT, C-alpha
# atoms of residues 16 and 62 at 2.8 A in the deposited model).
ff <- read(st, "forcefield-energies.csv")
ff <- ff[(!nzchar(ff$error) | is.na(ff$error)) & ff$lj < 0, ]
base <- merge(unique(use(c("CD-2", "CD-3", "CD-4", "CD-5"))[, setdiff(names(terms), "error")]), ff,
              by = c("file", "residues"))
el_targets <- c(vacuum = "coulomb", vacuum_nonlocal = "coulomb_nonlocal", screened = "coulomb_gb")
el_names <- c(vacuum = "Amber ff14SB Coulomb, every pair", vacuum_nonlocal = "Amber ff14SB Coulomb, non-neighbour residues",
              screened = "Amber ff14SB Coulomb + GBn2, non-neighbour residues")
el_fits <- do.call(rbind, lapply(names(el_targets), function(t) rbind(
  cbind(constant = "kel", target = paste0(el_names[[t]], ", mean of r^2"), through_origin(base[[el_targets[[t]]]], base$DGel_meansq)),
  cbind(constant = "kel", target = paste0(el_names[[t]], ", square of mean r"), through_origin(base[[el_targets[[t]]]], base$DGel_sqmean)))))
step1 <- rbind(
  cbind(constant = "klj", target = "Amber ff14SB Lennard-Jones", through_origin(base$lj, base$DGLJ)),
  el_fits,
  cbind(constant = "ktor", target = "Amber ff14SB backbone torsions (phi, psi)", through_origin(base$torsion_backbone, base$DGtor)),
  cbind(constant = "ktor", target = "Amber ff14SB all torsions", through_origin(base$torsion, base$DGtor)))
a6 <- thesis("annex06-cd2-gromos.csv")
g <- merge(use("CD-2"), a6, by.x = "entry", by.y = "pdb")
step1 <- rbind(step1,
  cbind(constant = "klj", target = "GROMOS96 VdW (annex 6)", through_origin(g$gromos_dGvdw, g$DGLJ)),
  cbind(constant = "kel", target = "GROMOS96 electrostatics (annex 6), mean of r^2", through_origin(g$gromos_dGel, g$DGel_meansq)),
  cbind(constant = "kel", target = "GROMOS96 electrostatics (annex 6), square of mean r", through_origin(g$gromos_dGel, g$DGel_sqmean)),
  cbind(constant = "ktor", target = "GROMOS96 torsion (annex 6)", through_origin(g$gromos_dGtor, g$DGtor)))
print(step1, digits = 4)
utils::write.csv(step1, file.path(out_dir, "step1-base-energies.csv"), row.names = FALSE)
# Both normalizations predict the same target, so their residual errors are
# comparable directly.
el_rows <- step1[step1$constant == "kel" & startsWith(step1$target, paste0(el_names[[el_target]], ",")), ]
el <- el_rows[which.min(el_rows$rmse), ]
el_norm <- if (grepl("square of mean", el$target)) "sqmean" else "meansq"
lj <- step1[step1$target == "Amber ff14SB Lennard-Jones", ]
tor <- step1[step1$target == "Amber ff14SB backbone torsions (phi, psi)", ]
keep("klj", lj$k, lj$se, lj$target)
keep("kel", el$k, el$se, el$target)
keep("ktor", tor$k, tor$se, tor$target)
el_of <- function(d) d[[paste0("DGel_", el_norm)]]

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
  d$contact_tor <- k("klj") * d$DGLJ + k("kel") * el_of(d) + k("ktor") * d$DGtor
  d$pack_full <- d$contact_tor + d$DGHBd
  d$fd <- fd_sum(d$file)
  assign(nm, d)
}
# The energy argument of each formulation: the help's, and the packing terms
# scaled by w1 as in DGfold (without and with DGHBd).
energies <- list(
  help = function(d) d$DGconf + d$contact_tor,
  w1 = function(d) d$DGconf + k("dgfold_w1") * d$contact_tor,
  w1_hbd = function(d) d$DGconf + k("dgfold_w1") * d$pack_full)
labels <- c(help = "DGconf + sum DGLJ + sum DGel + sum DGtor (help)",
            w1 = "DGconf + w1 (sum DGLJ + sum DGel + sum DGtor)",
            w1_hbd = "DGconf + w1 DGpack")
fit_lnkf <- function(name) {
  e4 <- energies[[name]](cd4); e5 <- energies[[name]](cd5)
  e <- c(e4, e5)
  margin <- min(e) / stats::median(e)
  row <- data.frame(formulation = labels[[name]], nonpositive = sum(e <= 0), minimum = min(e), median = stats::median(e),
                    min_over_median = margin, clearly_positive = all(e > 0) && margin > 0.1,
                    a1 = NA_real_, a2 = NA_real_, a3 = NA_real_, a4 = NA_real_, r = NA_real_, r_loo = NA_real_,
                    r_external = NA_real_, n = nrow(cd4), n_external = nrow(cd5))
  if (any(e <= 0)) return(list(row = row, fit = NULL))
  d4 <- data.frame(lnkf = cd4$lnkf, e = e4, n = cd4$residues, fd = cd4$fd)
  d5 <- data.frame(lnkf = cd5$lnkf, e = e5, n = cd5$residues, fd = cd5$fd)
  f <- stats::lm(lnkf ~ log(e) + log(n) + log(fd), data = d4)
  loo <- vapply(seq_len(nrow(d4)), function(i) stats::predict(stats::update(f, data = d4[-i, ]), d4[i, ]), 1.0)
  row[c("a1", "a2", "a3", "a4")] <- stats::coef(f)[c(2L, 3L, 4L, 1L)]
  row$r <- stats::cor(stats::fitted(f), d4$lnkf)
  row$r_loo <- stats::cor(loo, d4$lnkf)
  row$r_external <- stats::cor(stats::predict(f, d5), d5$lnkf)
  list(row = row, fit = f)
}
fits4 <- lapply(names(energies), fit_lnkf)
names(fits4) <- names(energies)
step4 <- do.call(rbind, lapply(fits4, `[[`, "row"))
print(step4, digits = 4)
utils::write.csv(step4, file.path(out_dir, "step4-folding-rate.csv"), row.names = FALSE)
terms4 <- rbind(cbind(set = "CD-4", cd4), cbind(set = "CD-5", cd5))
for (n in names(energies)) terms4[[paste0("energy_", n)]] <- energies[[n]](terms4)
utils::write.csv(terms4[, c("set", "entry", "residues", "lnkf", "DGconf", "contact_tor", "DGHBd", "fd",
                            paste0("energy_", names(energies)))],
                 file.path(out_dir, "step4-folding-rate-terms.csv"), row.names = FALSE)
# The help's formulation if its energy is clearly positive; otherwise the
# better w1 formulation among those that are.
ok <- step4$clearly_positive
lnkf_choice <- if (ok[1L]) "help" else {
  w <- which(ok & names(energies) != "help")
  if (!length(w)) stop("ln(kf): no formulation has a clearly positive energy")
  names(energies)[w[which.max(step4$r_loo[w])]]
}
# Simplified models with DGconf alone, linear or logarithmic: they would
# replace the chosen one if not worse (leave-one-out squared errors, paired
# t-test, p >= 0.05; and AIC).
e_chosen <- energies[[lnkf_choice]]
d4s <- data.frame(lnkf = cd4$lnkf, e = e_chosen(cd4), n = cd4$residues, fd = cd4$fd, conf = cd4$DGconf)
d5s <- data.frame(lnkf = cd5$lnkf, e = e_chosen(cd5), n = cd5$residues, fd = cd5$fd, conf = cd5$DGconf)
simple <- list(chosen = lnkf ~ log(e) + log(n) + log(fd), conf_linear = lnkf ~ conf, conf_log = lnkf ~ log(conf))
loo_error <- function(f) vapply(seq_len(nrow(d4s)), function(i) stats::predict(stats::lm(f, d4s[-i, ]), d4s[i, ]), 1.0) - d4s$lnkf
err_chosen <- loo_error(simple$chosen)
step4s <- do.call(rbind, lapply(names(simple), function(n) {
  f <- stats::lm(simple[[n]], d4s)
  e <- loo_error(simple[[n]])
  p5 <- stats::predict(f, d5s)
  data.frame(model = n, parameters = length(stats::coef(f)), r = stats::cor(stats::fitted(f), d4s$lnkf),
             r_loo = stats::cor(e + d4s$lnkf, d4s$lnkf), rmse_loo = sqrt(mean(e^2)), r_external = stats::cor(p5, d5s$lnkf),
             rmse_external = sqrt(mean((p5 - d5s$lnkf)^2)), AIC = stats::AIC(f), BIC = stats::BIC(f),
             p_loo_vs_chosen = if (n == "chosen") NA_real_ else stats::t.test(e^2, err_chosen^2, paired = TRUE)$p.value)
}))
print(step4s, digits = 4)
utils::write.csv(step4s, file.path(out_dir, "step4-folding-rate-simplified.csv"), row.names = FALSE)
similar <- step4s$model != "chosen" & (step4s$p_loo_vs_chosen >= 0.05 | step4s$AIC <= step4s$AIC[1L])
if (any(similar)) stop("ln(kf): a model with DGconf alone is not worse (", paste(step4s$model[similar], collapse = ", "),
                       "): adopt it in the R engine")
s4 <- summary(fits4[[lnkf_choice]]$fit)$coefficients
keep("lnkf", s4[c(2L, 3L, 4L, 1L), 1L], s4[c(2L, 3L, 4L, 1L), 2L], paste("CD-4:", labels[[lnkf_choice]]))

# 5. dgscr_pack -------------------------------------------------------------------
dec_path <- file.path(st, "decoy-terms.csv")
if (file.exists(dec_path)) {
  dec <- read(dec_path)
  dec <- dec[stats::complete.cases(dec[, c("DAnp", "DGw", "DGLJ", "DGel_meansq", "DGel_sqmean", "DGtor", "DGHBd", "rmsd")]), ]
  dec$wat <- k("knp") * dec$DAnp + k("kw") * dec$DGw
  dec$pack <- k("klj") * dec$DGLJ + k("kel") * el_of(dec) + k("ktor") * dec$DGtor + dec$DGHBd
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
