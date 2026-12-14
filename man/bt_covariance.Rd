\name{bt_covariance}
\alias{bt_covariance}
\alias{bt_covariance_at}
\alias{bt_covariance_code}
\title{Compile a random coefficient covariance}
\description{Resolve a design and group kernel into a common set of matrices and scalar weights. Evaluate the same expressions in JAGS or on named R draws. For heterogeneous variances the mean component variance is one before multiplication by the squared study scale.}
\usage{
bt_covariance(Z, groups, structure, correlation = NULL, labels = colnames(Z), index = NULL,
    weights = NULL, design = NULL, cor_scale = "cor", allocation = NULL)

bt_covariance_at(plan, draws)

bt_covariance_code(plan)
}
\arguments{
\item{Z}{Numeric coefficient design with one row per observation.}
\item{groups}{Positive semidefinite covariance of group memberships, expanded to the rows of Z.}
\item{structure}{One of us, diag, id, cs, hcs, ar, har or car.}
\item{correlation}{Scalar prior or an LKJ declaration for an unrestricted correlation matrix.}
\item{labels}{Unique names of coefficient axes.}
\item{index}{Numeric index distances for continuous autoregression.}
\item{allocation}{Optional SD-component declaration for the block. Under total variance, squared multipliers sum to one. The default mean-variance convention sets their mean to one. The normalized concentrations are provided via \code{weights}.}
\item{weights}{Optional Dirichlet concentrations for the component variance shares.}
\item{design}{Optional training design for prediction.}
\item{cor_scale}{Scale of a scalar prior. Use cor, fisher_z or logit.}
\item{plan}{A resolved covariance declaration.}
\item{draws}{Numeric matrix of draws with columns named by plan coordinates.}
}
\value{A locked plan, a list of matrices of weights, standard deviations and correlations, or JAGS expressions in kernel order.}
\examples{
Z <- cbind(one = 1, x = c(-1, 0, 1))
p <- bt_covariance(Z, matrix(1,3,3), "us")
bt_covariance_code(p)
}
