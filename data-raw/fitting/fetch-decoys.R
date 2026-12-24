# Download the two decoy sets of the thesis (CD-6 and CD-7), on which the
# selection function DGscr was validated (data-raw/fitting/README.md).
#
# Run from the package root:  Rscript data-raw/fitting/fetch-decoys.R
#
# The archives are saved unchanged in data-raw/fitting/structures/decoys/
# (git-ignored, about 520 MB) and are not unpacked; their members are counted
# and written to data-raw/fitting/structures/decoys/manifest.csv.
#   CD-6: Rosetta all-atom decoys of 62 proteins (Tsai et al. 2003, Proteins
#         53, 76-87), as deposited by the Baker lab on Zenodo
#         (doi:10.5281/zenodo.48780, CC0).
#   CD-7: I-TASSER decoy set II, 56 proteins (Zhang and Zhang 2010, PLoS ONE
#         5, e15386), from https://zhanggroup.org/decoys/.

out <- file.path("data-raw", "fitting", "structures", "decoys")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sets <- data.frame(
  dataset = c("CD-6", "CD-7"),
  file = c("rosetta_decoys_62proteins.tgz", "itasser_decoy_set_II.tar.gz"),
  url = c("https://zenodo.org/records/48780/files/rosetta_decoys_62proteins.tgz?download=1",
          "https://zhanggroup.org/decoys/refined_decoys/decoy_set.tar.gz"))
options(timeout = 3600)
for (k in seq_len(nrow(sets))) {
  path <- file.path(out, sets$file[k])
  if (!file.exists(path)) utils::download.file(sets$url[k], path, mode = "wb", quiet = TRUE)
}
members <- lapply(file.path(out, sets$file), function(path) utils::untar(path, list = TRUE))
sets$bytes <- file.size(file.path(out, sets$file))
sets$sha256 <- vapply(file.path(out, sets$file), function(f) digest::digest(file = f, algo = "sha256"), "")
sets$pdb_files <- vapply(members, function(m) sum(grepl("\\.(pdb|ent)(\\.gz)?$", m, ignore.case = TRUE)), 0)
sets$members <- lengths(members)
utils::write.csv(sets, file.path(out, "manifest.csv"), row.names = FALSE)
print(sets[, c("dataset", "file", "bytes", "members", "pdb_files")])
# Folders (one per protein) and files per folder, for the record.
for (k in seq_along(members)) {
  top <- unique(sub("/.*", "", members[[k]]))
  second <- unique(sub("^([^/]*/[^/]*)/.*", "\\1", members[[k]][grepl("^[^/]*/[^/]*/", members[[k]])]))
  cat(sets$dataset[k], ":", length(top), "top-level entries,", length(second), "second-level folders\n")
}
