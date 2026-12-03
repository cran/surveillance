\name{tidy.sts}
\alias{tidy.sts}
\alias{as.data.frame.sts}
\alias{as.data.frame,sts-method}
\title{
  Convert an \code{"sts"} Object to a Data Frame
}
\description{
  The \code{as.data.frame} method for \code{"\linkS4class{sts}"} objects
  \code{cbind}s the following slots into a \emph{wide} data frame (one
  row per observation time): \code{observed}, \code{epoch}, \code{state},
  \code{alarm}, \code{upperbound}, \code{populationFrac} (as
  \code{population}), \code{freq}, and \code{epochInPeriod}.

  The \code{tidy.sts} function additionally \code{\link{reshape}}s
  multivariate time series into the \emph{long} format (one row per
  time \eqn{\times}{per} unit), adding a \code{unit} column as well as
  the useful \code{epoch} transformations \code{year},
  \code{epochInYear}, and \code{date}.  This \dQuote{tidy} format is
  particularly useful for regression models or plotting functions.
  The \code{tidy.sts} function is also registered as a method of
  \code{\link[generics]{tidy}} when that generic is loaded.
}
\usage{
tidy.sts(x, ...)

\method{as.data.frame}{sts}(x, ..., tidy = FALSE, as.Date = x@epochAsDate)
}
\arguments{
  \item{x}{an object of class \code{"\linkS4class{sts}"}.}
  \item{\dots}{unused (argument of the generic).}
  \item{tidy}{logical indicating if \code{tidy.sts} should be called.}
  \item{as.Date}{logical indicating if \code{epoch} should be of class
    \code{"\link{Date}"}.  Ignored in the \code{tidy} case, where
    \code{epoch} remains numeric and an extra column \code{date} is
    added.}
}
\value{
  a data frame combining slots of the \code{"sts"} input.

  For \code{as.data.frame}, the number of rows equals the number of time
  points, \code{nrow(x)}, and there are two special columns:

  \item{freq}{for weekly or daily data and if \code{x@epochAsDate} is
    \code{TRUE}, the number of samples in the current year, otherwise
    \code{x@freq}.}
  \item{epochInPeriod}{the epoch fraction within the current year,
    \code{epochInYear(x)/freq}.}

  For \code{tidy.sts}, the resulting data frame has one row for each
  combination of \code{epoch} and \code{unit}, the latter a factor with
  levels the \code{colnames(x)}.  It contains the above special columns
  plus the following extra time variables:

  \item{year}{numeric, from \code{year(x)}.}
  \item{epochInYear}{numeric, the day/week/month number
    (or, more generally, \dQuote{\link{cycle}} within \code{x@freq}),
    from \code{epochInYear(x)}.}
  \item{date}{\code{"\link{Date}"}, from \code{epoch(x, as.Date=TRUE)}
    if possible, otherwise \code{NA} (for non-standard
    \code{\link{frequency}(x)} if \code{x@epochAsDate} is false).}
}
\author{
  Sebastian Meyer
}
\examples{
data("momo")
momo

momolong <- tidy.sts(momo)
head(momolong, 3)
str(momolong)

momowide <- as.data.frame(momo)
str(momowide, vec.len = 2)  # unit-specific columns, like "sts" matrix slots
stopifnot(nrow(momowide) == nrow(momo))

## tidy.sts() is the same as as.data.frame(<sts>, tidy = TRUE)
stopifnot(identical(as.data.frame(momo, tidy = TRUE), momolong))
}
\keyword{manip}
\keyword{ts}
