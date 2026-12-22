\name{pdc_trivial_columns}
\alias{pdc_trivial_columns}
\title{Trivial descriptor columns}
\description{
Finds the descriptor columns of a result table that carry no information
about the proteins of that table: columns without any defined value, and
columns whose defined values are all equal (variance 0). The R engine
calculates every combination of index, modifier, group and invariant,
including those that are constant by construction (for example the mean of
an unmodified property over a residue-type group, which is the residue's own
value); this function, or \code{drop_trivial = TRUE} in
\code{\link{pdc_calculate}}, removes them afterwards.
}
\usage{
pdc_trivial_columns(x, tolerance = 1e-10)
}
\arguments{
\item{x}{A result of \code{\link{pdc_calculate}} (column \code{id}, then
  descriptors; undefined values \code{NA}) or of \code{\link{pdc_run}}
  (undefined values -9999, as marked by the JAR's output, or \code{NA}).}
\item{tolerance}{Relative tolerance: a column whose defined values span at
  most \code{tolerance} times their largest absolute value is constant. The
  default absorbs rounding, for example a mean of identical values summed in
  floating point.}
}
\details{
A column is trivial when it has no defined value, or when it has at least one
and its defined values are all equal within \code{tolerance}; a column with a
single defined value among several proteins is therefore trivial too.
Undefined values do not count as a value: a column with the same value
wherever it is defined is trivial even if it is undefined for some proteins.
With fewer than two proteins only columns without any defined value are
trivial (with a warning of class \code{protdcal_trivial_warning}).

Triviality is a property of the data set, not of the descriptor: a column
can vary in one set of proteins and be constant in another (for example the
maximum of an index over a protein, when every protein contains the residue
with the largest value). Decide which columns to drop on the whole data set,
or on the training set, and drop the same columns from any other data set,
for example with \code{x[, setdiff(names(x), trivial)]}. Results calculated in
several parts should be combined before the trivial columns are determined.

ProtDCal itself (the JAR engine) instead leaves a fixed list of combinations
out of its output, whatever the data (the residue-type groups with
unmodified property indices accept only \code{N1}, \code{N2}, \code{N3};
discrepancy D022 in \code{ENGINE_DISCREPANCIES.md}).
}
\value{
A character vector with the names of the trivial columns, in table order.
}
\seealso{\code{\link{pdc_calculate}} (argument \code{drop_trivial}).}
\examples{
seqs <- c(a = "AAC", b = "AACC", c = "ACCC")
x <- pdc_calculate(seqs, c("Mw_NO_ALA_N1", "Mw_NO_ALA_Ar", "Mw_NO_TRP_N1"))
pdc_trivial_columns(x)
pdc_calculate(seqs, c("Mw_NO_ALA_N1", "Mw_NO_ALA_Ar", "Mw_NO_TRP_N1"),
              drop_trivial = TRUE)
}
