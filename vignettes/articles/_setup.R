# Shared setup of the descriptor reference (vignettes/articles/*.Rmd, pages of
# the package website only). The documents are knitted with vignettes/articles
# as the working directory; values are computed from the package source two
# levels up, so the tables always show what the R engine computes.

pkgload::load_all(normalizePath(file.path("..", "..")), quiet = TRUE, export_all = TRUE)
knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE, comment = "")

# Markdown table without row names.
md_table <- function(x, ...) knitr::kable(x, format = "pipe", row.names = FALSE, ...)

# Shortest text of a number as stored in the package.
num <- function(x) format(x, digits = 15, drop0trailing = TRUE, trim = TRUE)
