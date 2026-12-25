\name{pdc_freeze}
\alias{pdc_freeze}
\alias{print.pdc_feature_set}
\title{Freeze the descriptors of a result for exact replay}
\description{
A model trained on descriptors needs the same descriptors, calculated in the
same way, for every new protein. \code{pdc_freeze()} records the columns of
a result of \code{\link{pdc_calculate}} together with everything that
determines their values: the custom properties and groups, the settings,
and the identity of the engine. \code{pdc_calculate(x, features)} then
calculates exactly those columns for the proteins \code{x}, and refuses to
do so if the values could differ.
}
\usage{
pdc_freeze(x, columns = NULL)
}
\arguments{
\item{x}{A result of \code{\link{pdc_calculate}}, for example after
  \code{drop_trivial = TRUE}.}
\item{columns}{Names of the columns to freeze, among the descriptors and
  project functions of the calculation; by default every column of
  \code{x} but \code{id}. They are kept in the order of the calculation.}
}
\details{
The same tag can mean different values in the two engines: the R engine
corrects what ProtDCal 4 computes differently from its documentation
(JAR engine page of the package website,
\url{https://ruizblanco.github.io/r-protdcal/articles/jar-engine.html}). A feature set
therefore records its engine, and its replay is refused
(\code{protdcal_feature_set_error}), before any calculation, when
\itemize{
\item another engine is given;
\item for the R engine, its constants file differs in version or SHA-256
  (\code{\link{pdc_constants}});
\item for the JAR engine, the JAR or one of the two libraries it loads
  differs (the libraries of the graphical interface do not matter), or it
  prints another number of decimals.
}
A feature set frozen with another version of the package is replayed with a
warning of class \code{protdcal_feature_set_warning}: values differ only
where a definition changed between the versions.

The replay takes no \code{project}, \code{properties}, \code{groups},
\code{settings} or \code{drop_trivial}: they come from the feature set. It
may use any number of workers and return residue values. A feature set is
a plain list; keep it with \code{saveRDS()} beside the model.
}
\value{
An object of class \code{pdc_feature_set}: a list with the package version,
the engine identity (\code{engine}), the descriptor tags
(\code{descriptors}) and project functions (\code{functions}) to calculate,
and the custom \code{properties}, \code{groups} and \code{settings}.
}
\seealso{\code{\link{pdc_calculate}}, \code{\link{pdc_trivial_columns}}}
\examples{
seqs <- c(p1 = "MKTAYIAKQRQISFVKSHFSRQ", p2 = "ACDEFGHIKLMNPQRSTVWY",
          p3 = "GSHMLEDPV")
train <- pdc_calculate(seqs, c("Mw_NO_PRT_N1", "HP_NO_NPR_Ar", "Mw_NO_TRP_N1"),
                       drop_trivial = TRUE)
features <- pdc_freeze(train)
features
pdc_calculate(c(q1 = "WWYKACDE"), features)
}
