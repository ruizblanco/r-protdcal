# Download the PDB entries of the thesis datasets used to fit the constants
# of the R engine (data-raw/fitting/README.md).
#
# Run from the package root:  Rscript data-raw/fitting/fetch-structures.R
#
# Entries are read from the thesis tables in data-raw/fitting/thesis/ and
# saved, compressed and unchanged, as data-raw/fitting/structures/raw/<ID>.pdb.gz
# (git-ignored). Files already present are kept. An entry that the PDB has
# removed is taken from the wwPDB archive of obsolete entries; an entry
# without a file in PDB format is saved in mmCIF format (<ID>.cif.gz). The
# result of every entry is written to data-raw/fitting/structures/manifest.csv.

root <- file.path("data-raw", "fitting")
out <- file.path(root, "structures", "raw")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_table <- function(name) utils::read.csv(file.path(root, "thesis", name), stringsAsFactors = FALSE)
entries <- rbind(
  data.frame(dataset = "CD-1", entry = read_table("annex02-cd1-hydrophobic.csv")$pdb),
  data.frame(dataset = "CD-2", entry = read_table("annex07-cd2-stability.csv")$pdb),
  data.frame(dataset = "CD-3", entry = read_table("annex10-cd3-stability-external.csv")$pdb),
  data.frame(dataset = "CD-4", entry = read_table("annex03-cd4-folding-rate.csv")$pdb),
  data.frame(dataset = "CD-5", entry = read_table("annex04-cd5-folding-rate-external.csv")$pdb))
entries$pdb <- toupper(substr(entries$entry, 1L, 4L))
ids <- sort(unique(entries$pdb))
cat(length(ids), "PDB entries for", nrow(entries), "dataset entries\n")

target <- function(id, ext = "pdb") file.path(out, sprintf("%s.%s.gz", id, ext))
fetch <- function(urls, files) {
  if (!length(urls)) return(logical())
  # Several files at once with libcurl; failures leave no file behind.
  res <- tryCatch(suppressWarnings(utils::download.file(urls, files, method = "libcurl", quiet = TRUE, mode = "wb")),
                  error = function(e) NULL)
  ok <- file.exists(files) & file.size(files) > 100
  unlink(files[!ok])
  ok
}
in_batches <- function(ids, url, ext = "pdb") {
  todo <- ids[!file.exists(target(ids, ext))]
  for (batch in split(todo, ceiling(seq_along(todo) / 50))) {
    fetch(url(batch), target(batch, ext))
    cat(".")
  }
  cat("\n")
}

# 1. Current entries, PDB format.
in_batches(ids, function(id) sprintf("https://files.rcsb.org/download/%s.pdb.gz", id))

# 2. What is missing: removed (obsolete) entries, or entries without PDB format.
holdings <- function(id) {
  text <- tryCatch(suppressWarnings(readLines(sprintf("https://data.rcsb.org/rest/v1/holdings/status/%s", id), warn = FALSE)),
                   error = function(e) "")
  text <- paste(text, collapse = "")
  status <- sub('.*"status":"([A-Z_]+)".*', "\\1", text)
  if (identical(status, text)) status <- "UNKNOWN"
  status
}
superseded <- function(id) {
  text <- tryCatch(suppressWarnings(readLines(sprintf("https://data.rcsb.org/rest/v1/holdings/removed/%s", id), warn = FALSE)),
                   error = function(e) "")
  ids <- regmatches(text, gregexpr('"id_codes_replaced_by":\\[[^]]*\\]', paste(text, collapse = "")))[[1L]]
  if (!length(ids)) return("")
  paste(regmatches(ids, gregexpr("[0-9][A-Z0-9]{3}", ids))[[1L]], collapse = " ")
}
manifest <- data.frame(pdb = ids, status = "CURRENT", format = "pdb", superseded_by = "", source = "rcsb", stringsAsFactors = FALSE)
missing <- ids[!file.exists(target(ids))]
for (id in missing) {
  i <- match(id, ids)
  manifest$status[i] <- holdings(id)
  if (manifest$status[i] == "REMOVED") {
    manifest$superseded_by[i] <- superseded(id)
    url <- sprintf("https://files.wwpdb.org/pub/pdb/data/structures/obsolete/pdb/%s/pdb%s.ent.gz", tolower(substr(id, 2L, 3L)), tolower(id))
    manifest$source[i] <- if (fetch(url, target(id))) "wwpdb-obsolete" else "not found"
  } else if (fetch(sprintf("https://files.rcsb.org/download/%s.cif.gz", id), target(id, "cif"))) {
    manifest$format[i] <- "cif"
  } else {
    manifest$source[i] <- "not found"
  }
}

file <- ifelse(manifest$format == "cif", target(manifest$pdb, "cif"), target(manifest$pdb))
manifest$file <- basename(file)
manifest$bytes <- ifelse(file.exists(file), file.size(file), NA)
manifest$sha256 <- vapply(file, function(f) if (file.exists(f)) digest::digest(file = f, algo = "sha256") else "", "")
manifest$datasets <- vapply(manifest$pdb, function(id) paste(unique(entries$dataset[entries$pdb == id]), collapse = " "), "")
manifest$source[is.na(manifest$bytes)] <- "not found"
utils::write.csv(manifest, file.path(root, "structures", "manifest.csv"), row.names = FALSE)
print(table(manifest$status, manifest$source))
cat(sum(!is.na(manifest$bytes)), "of", length(ids), "entries saved,", round(sum(manifest$bytes, na.rm = TRUE) / 2^20, 1), "MB\n")
