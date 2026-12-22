# Renders the R engine tables to HTML in docs/tables/_html (git-ignored).
# Run from the repository root:  Rscript docs/tables/render.R
# Needs rmarkdown, knitr, pkgload and pandoc.

files <- list.files("docs/tables", pattern = "\\.Rmd$", full.names = TRUE)
out <- normalizePath(file.path("docs", "tables", "_html"), mustWork = FALSE)
dir.create(out, showWarnings = FALSE)
for (f in files) {
  rmarkdown::render(f, output_dir = out, quiet = TRUE, envir = new.env())
  cat("rendered", basename(f), "\n")
}
