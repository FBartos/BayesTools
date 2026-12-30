\name{bt_covariance}
\alias{bt_covariance}
\alias{bt_covariance_at}
\alias{bt_covariance_code}
\alias{bt_correlation_factor}
\title{Compile a random coefficient covariance}
\description{Resolve a design and group kernel into a common set of matrices and scalar weights. Evaluate the same expressions in JAGS or on named R draws. For heterogeneous variances the squared multipliers across distinct SDs have mean one by default and sum one with \code{total_variance}.}
\usage{
bt_covariance(Z, groups, structure, correlation = NULL, labels = colnames(Z), index = NULL,
    weights = NULL, design = NULL, cor_scale = "cor", allocation = NULL, units = list())

bt_covariance_at(plan, draws)

bt_covariance_code(plan)

bt_correlation_factor(program, plan, prefix, inclusion = 1, label = NULL)
}
\arguments{
\item{Z}{Numeric coefficient design with one row per observation.}
\item{groups}{Positive semidefinite covariance of group memberships, expanded to the rows of Z.}
\item{structure}{One of us, diag, id, cs, hcs, ar, har or car.}
\item{correlation}{Scalar prior or an LKJ declaration for an unrestricted correlation matrix.}
\item{labels}{Unique names of coefficient axes.}
\item{index}{Numeric index distances for continuous autoregression.}
\item{allocation}{Optional SD-component declaration for the block. Under total variance, squared multipliers sum to one. The default mean-variance convention sets their mean to one. These sums and means use one contribution per distinct SD. The normalized concentrations are provided via \code{weights}.}
\item{weights}{Optional Dirichlet concentrations for the component variance shares.}
\item{design}{Optional training design for prediction.}
\item{units}{List of exchangeable units in a diagonal or unrestricted
coefficient design. Each unit declares a unique \code{label}, design
\code{columns}, level \code{cells} and a matrix of cell \code{weights}.
Its columns share one SD and have zero mutual correlations. An unrestricted
block can contain at most one unit with more than one column.}
\item{cor_scale}{Scale of a scalar prior. Use cor, fisher_z or logit.}
\item{plan}{A resolved covariance declaration.}
\item{draws}{Numeric matrix of draws with columns named by plan coordinates.}
\item{program}{A \code{\link{bt_program}} that receives the correlation coordinates.}
\item{prefix}{Start of the names of these coordinates.}
\item{inclusion}{Probability to include all correlations of an unrestricted matrix with
one gate, whose name is the \code{prefix} followed by \code{correlated}. The effects of
a model without them are uncorrelated.}
\item{label}{Label of this gate, by default its name.}
}
\details{The plan maps each design coordinate to \code{sd_labels} via
\code{sd_index}. A multi-column unit comes first in the LKJ vine.
Its leading block is the identity. The remaining partial correlations
retain their original symmetric beta laws for the full design dimension.
Covariance evaluation returns SD multipliers in original design order.}
\value{A locked plan, a list of matrices of weights, standard deviations and correlations, or JAGS expressions in kernel order.
\code{bt_correlation_factor} returns the names of the entries of the lower Cholesky
factor of the correlation matrix, with \code{"0"} for entries that are always zero.}
\examples{
Z <- cbind(one = 1, x = c(-1, 0, 1))
p <- bt_covariance(Z, matrix(1,3,3), "us")
bt_covariance_code(p)
}
