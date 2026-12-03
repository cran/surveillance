#######################################
### Hook functions for package start-up
#######################################

.onLoad <- function (libname, pkgname)
{
    ## run long examples by default in an interactive session
    .Options$allExamples$default <- interactive() ||
        ## or if requested for an exhaustive check run
        nzchar(Sys.getenv("_R_SURVEILLANCE_ALL_EXAMPLES_"))
    ## initialize option values from defaults
    reset.surveillance.options()
}

## .onAttach <- function (libname, pkgname)
## {
##     VERSION <- packageVersion(pkgname, lib.loc=libname)
##     packageStartupMessage("This is ", pkgname, " ", VERSION, "; ",
##                           "see ", sQuote(paste0("package?", pkgname)), " or\n",
##                           "https://EE-hub.codeberg.page/surveillance/",
##                           " for an overview.")
## }



#############################
### Internal helper functions
#############################


### Determines multiplicities in a matrix (or data frame)
### and returns unique rows with appended column of counts
### using spatstat.geom's multiplicity methods

countunique <- function (x) unique(cbind(x, COUNT = multiplicity(x)))


### Checks if an R object is scalar, i.e., a numeric vector of length 1

isScalar <- function (x) length(x) == 1L && is.vector(x, mode = "numeric")


### backports of base R utilities

## deparse as a single character string
if (getRversion() < "4.0.0") {
    deparse1 <- function(expr, collapse = " ", width.cutoff = 500L, ...)
        paste(deparse(expr, width.cutoff, ...), collapse = collapse)
}

## NULL coalescing operator
if (getRversion() < "4.4.0") {
    `%||%` <- function(x, y) if(is.null(x)) y else x
}
