\name{prior_informed}
\alias{prior_informed}
\alias{prior_informed_medicine_names}
\title{Calibrated medical and psychology priors}
\description{
Retrieve a calibrated scalar law by field, parameter and measure.
\code{prior_informed_medicine_names} lists the medical fields available
across the registry.
}
\usage{
prior_informed(name, parameter = NULL, type = "smd")

prior_informed_medicine_names
}
\arguments{
\item{name}{A medical subfield, \code{"Cochrane"} for the pooled
calibration, or one of \code{"van Erp"} and \code{"Oosterwijk"}.}
\item{parameter}{For medicine, specify \code{"effect"} or
\code{"heterogeneity"}. Each psychology name already identifies one role.}
\item{type}{For medicine, use \code{"smd"}, \code{"logOR"}, \code{"logRR"},
\code{"RD"} or \code{"logHR"}.}
}
\details{
Medical calibrations follow \insertCite{bartos2021bayesian,bartos2023empirical}{BayesTools}.
Effect priors use centered Student distributions. Heterogeneity priors
use inverse gamma distributions, except for risk differences which use
half-Normal laws. The hazard ratio calibration is available only for
Cochrane. Some subfields are available for a subset of the measures.
An unavailable combination fails without substituting a pooled law.

The psychology calibrations are the van Erp heterogeneity prior
\insertCite{erp2017estimates}{BayesTools} and the Oosterwijk effect prior
\insertCite{gronau2017bayesian}{BayesTools}.
}
\value{
A \code{bt_law} with a \code{provenance} attribute recording the bibliographic
key, field, canonical name, metric, parameter and calibration revision.
The registry names are a character vector.
}
\examples{
airways <- prior_informed("Airways", "effect")
bt_quantile(airways, c(.025, .975))
prior_informed("van Erp")
}
\references{
\insertAllCited{}
}
