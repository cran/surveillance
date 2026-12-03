\name{twinSIR_cox}
\alias{cox}

\title{
Identify Endemic Components in an Intensity Model
}

\description{
\code{cox()} \code{\link[=terms.formula]{terms}} are marked
\dQuote{special} in formulae of the functions \code{\link{twinSIR}} and
\code{\link{simEpidata}} to be interpreted as endemic components,
i.e., variables acting multiplicatively on the baseline infection intensity.
}

\usage{
cox(x)
}
\arguments{
\item{x}{a variable from the modelled \code{\link{epidata}}.}
}
\value{
the trivial \code{identity(x)}: it simply returns its argument.
}
