\name{bt_explained_variance}
\alias{bt_explained_variance}
\title{Variance that the terms of a design explain}
\description{Computes the variance of the linear predictor over the rows of a
design for every draw of its coefficients.}
\usage{
bt_explained_variance(design, coefficients, weights = NULL)
}
\arguments{
\item{design}{A design from \code{\link{bt_design}()}. Its intercept explains
no variance.}
\item{coefficients}{A numeric matrix with one row for each draw and one named
column for each column of the design.}
\item{weights}{Nonnegative weights of the rows, or \code{NULL} for equal ones.}
}
\value{A list with the variance \code{total} of all terms together for each
draw, and the matrix \code{terms} of the variances that each term explains on
its own. With correlated predictors these do not add up to the \code{total}.}
\seealso{\code{\link{bt_total_budget}()}, \code{\link{bt_r2_draws}()}.}
\examples{
design <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, -1, 1, 0)))
draws <- matrix(c(0, 0.2, 0.1), 1, dimnames = list(NULL, design$ids))
bt_explained_variance(design, draws)
}
