# R engine terms of the decoy sets CD-6 (Rosetta) and CD-7 (I-TASSER set II),
# for the choice of the weight of DGpack in DGscr (decision D070).
#
# DGscr = DGwat + dgscr_pack DGpack, with DGwat = knp sum DAnp + kw sum DGw
# and DGpack = klj sum DGLJ + kel sum DGel + ktor sum DGtor + DGHBd: every
# candidate is a linear combination of the raw terms, so they are calculated
# once, with the constants file at unit values (every fitted factor 1, every
# intercept 0; fitting-helpers.R); fit-constants.R combines them. DGel is
# given under both normalizations (D073).
#
# The R engine needs about 15 s per decoy and worker, so all 32,035 decoys
# would take more than a day: a fixed random sample of each protein's decoys
# is used (second argument, 40 by default; seed 1), with its native. Both
# candidates of D070 are compared on the same sample.
#
# Run from the package root after fetch-decoys.R, with the archives unpacked
# into structures/decoys/extracted/ (see the README):
#   Rscript data-raw/fitting/decoy-terms.R 6 40
# Writes data-raw/fitting/structures/decoy-terms.csv (one row per structure:
# set, protein, file, native or decoy, residues, C-alpha RMSD to the native
# in A, terms). Each protein is saved to structures/decoy-batches/ and an
# interrupted run resumes from there.

suppressMessages(pkgload::load_all(".", quiet = TRUE))
source(file.path("data-raw", "fitting", "fitting-helpers.R"))
unit_constants()
el_norm <- engine_el_norm()
args <- commandArgs(TRUE)
workers <- if (length(args)) as.integer(args[[1L]]) else 4L
per_protein <- if (length(args) > 1L) as.integer(args[[2L]]) else 40L
root <- file.path("data-raw", "fitting", "structures")
ext <- file.path(root, "decoys", "extracted")
batch_dir <- file.path(root, "decoy-batches")
dir.create(batch_dir, showWarnings = FALSE)

# Rosetta (Das et al. 2007): natives/<id>.pdb; 100 low-score and 20 first
# decoys per protein (some in OLD/ folders), named <id><chain>_...
ros <- file.path(ext, "rosetta", "rosetta_decoys_62proteins")
ros_natives <- list.files(file.path(ros, "natives"), "\\.pdb$", full.names = TRUE, recursive = TRUE)
ros_decoys <- c(list.files(file.path(ros, "first_decoys"), "\\.pdb$", full.names = TRUE, recursive = TRUE),
                list.files(file.path(ros, "low_score_decoys"), "\\.pdb$", full.names = TRUE, recursive = TRUE))
rosetta <- data.frame(set = "CD-6", protein = tolower(substr(basename(ros_decoys), 1L, 4L)), file = ros_decoys)
# The native of the 1tif decoys is filed as 2tif.
native_id <- ifelse(rosetta$protein == "1tif", "2tif", rosetta$protein)
rosetta$native <- ros_natives[match(native_id, tolower(substr(basename(ros_natives), 1L, 4L)))]
# I-TASSER decoy set II (Zhang and Zhang 2010): <id>.native.pdb and the
# decoys <id>/em_d*.pdb of <id>.tar.bz2.
it <- file.path(ext, "itasser", "decoy_set")
it_natives <- list.files(it, "\\.native\\.pdb$", full.names = TRUE)
itasser <- do.call(rbind, lapply(it_natives, function(n) {
  id <- sub("\\.native\\.pdb$", "", basename(n))
  d <- list.files(file.path(it, id), "^em_d.*\\.pdb$", full.names = TRUE)
  data.frame(set = rep("CD-7", length(d)), protein = rep(id, length(d)), file = d, native = rep(n, length(d)))
}))
decoys <- rbind(rosetta, itasser)
stopifnot(!anyNA(decoys$native))
cat(nrow(decoys), "decoys of", length(unique(paste(decoys$set, decoys$protein))), "proteins\n")
set.seed(1L)
decoys <- decoys[order(decoys$set, decoys$protein, decoys$file), ]
decoys <- do.call(rbind, lapply(split(decoys, paste(decoys$set, decoys$protein)), function(x)
  x[sort(sample.int(nrow(x), min(per_protein, nrow(x)))), ]))
cat(nrow(decoys), "decoys in the sample\n")

# C-alpha coordinates by residue number, first model, first alternate
# location; RMSD after optimal superposition (Kabsch) over the residues the
# two structures share.
ca_of <- function(path) {
  x <- readLines(path, warn = FALSE)
  end <- grep("^ENDMDL", x)
  if (length(end)) x <- x[seq_len(end[[1L]])]
  x <- x[startsWith(x, "ATOM  ") & substr(x, 13L, 16L) == " CA " & substr(x, 17L, 17L) %in% c(" ", "A")]
  x <- x[!duplicated(substr(x, 23L, 27L))]
  m <- cbind(as.numeric(substr(x, 31L, 38L)), as.numeric(substr(x, 39L, 46L)), as.numeric(substr(x, 47L, 54L)))
  rownames(m) <- trimws(substr(x, 23L, 27L))
  m
}
rmsd <- function(a, b) {
  k <- intersect(rownames(a), rownames(b))
  if (length(k) < 3L) return(NA_real_)
  a <- scale(a[k, ], scale = FALSE)
  b <- scale(b[k, ], scale = FALSE)
  s <- svd(crossprod(a, b))
  d <- sign(det(s$v %*% t(s$u)))
  r <- s$v %*% diag(c(1, 1, d)) %*% t(s$u)
  sqrt(mean(rowSums((a %*% t(r) - b)^2)))
}

proj <- pdc_project(c("DAnp", "DGw", "DGLJ", "DGel", "DGtor"), invariants = "Ar", functions = "DGHBd", input = "pdb")
groups <- split(decoys, paste(decoys$set, decoys$protein))
out <- lapply(names(groups), function(g) {
  saved <- file.path(batch_dir, paste0(gsub("[^A-Za-z0-9-]", "_", g), ".rds"))
  # Proteins saved before the normalization was recorded used the mean of
  # r^2; a protein saved with the other normalization is calculated again.
  if (file.exists(saved)) {
    res <- readRDS(saved)
    if (is.null(res$el_norm)) res$el_norm <- "meansq"
    if (is.null(res$path)) res$path <- rownames(res)
    if (res$el_norm[1L] == el_norm) return(res)
  }
  x <- groups[[g]]
  files <- c(x$native[1L], x$file)
  v <- tryCatch(pdc_calculate(files, project = proj, workers = workers), error = function(e) NULL)
  if (is.null(v)) {
    # One structure that cannot be read leaves the others: file by file.
    v <- do.call(rbind, lapply(files, function(f)
      tryCatch(pdc_calculate(f, project = proj), error = function(e) NULL)))
  }
  native_ca <- ca_of(files[1L])
  n_res <- vapply(files, function(f) nrow(ca_of(f)), 1L)
  r <- vapply(files, function(f) rmsd(ca_of(f), native_ca), 1.0)
  ids <- basename(files)
  k <- match(ids, v$id)
  res <- data.frame(set = x$set[1L], protein = x$protein[1L], file = ids, native = c(TRUE, rep(FALSE, nrow(x))),
                    residues = unname(n_res), rmsd = round(unname(r), 4),
                    DAnp = v$DAnp_NO_PRT_Ar[k] * n_res, DGw = v$DGw_NO_PRT_Ar[k] * n_res,
                    DGLJ = v$DGLJ_NO_PRT_Ar[k] * n_res, DGel = v$DGel_NO_PRT_Ar[k] * n_res,
                    DGtor = v$DGtor_NO_PRT_Ar[k] * n_res, DGHBd = v$DGHBd[k], el_norm = el_norm, path = files)
  saveRDS(res, saved)
  message(g, ": ", nrow(x), " decoys")
  res
})
terms <- do.call(rbind, out)
rownames(terms) <- NULL
terms$radius_ratio <- vapply(terms$path, function(f) {
  p <- tryCatch(pdc_read_pdb(f)[[1L]], error = function(e) NULL)
  if (is.null(p)) NA_real_ else radius_ratio(p$structure$backbone$CA)
}, 1.0, USE.NAMES = FALSE)
el <- mapply(function(d, r, n) unlist(dgel_both(d, r, n)), terms$DGel, terms$radius_ratio, terms$el_norm)
terms$DGel_meansq <- el["meansq", ]
terms$DGel_sqmean <- el["sqmean", ]
terms <- terms[, setdiff(names(terms), c("DGel", "el_norm", "path"))]
utils::write.csv(terms, file.path(root, "decoy-terms.csv"), row.names = FALSE)
cat(nrow(terms), "structures,", sum(!stats::complete.cases(terms)), "with missing values\n")
