\name{prior_random}
\alias{prior_random}
\alias{prior_lkj}
\alias{random_block}
\alias{random_covariance}
\alias{random_monitor}
\alias{random_new_levels}
\alias{random_sd_source}
\alias{random_variance_allocation}
\alias{allocation_ref}
\title{Declare random effects and variance allocations}
\description{Describe random coefficient blocks before binding them to a fitted design. The downstream model determines which declarations it can resolve.}
\usage{
prior_random(..., sd = NULL, covariance = NULL, cor = NULL, monitor = random_monitor(),
    new_levels = random_new_levels(), allocation = NULL, parameterization = NULL)

prior_lkj(eta = 1, include_correlation = TRUE, include_primitives = FALSE)

random_block(sd = NULL, covariance = NULL, cor = NULL, monitor = NULL, new_levels = NULL,
    terms = NULL, contrasts = NULL, sd_source = NULL, parameterization = NULL)

random_covariance(structure = NULL, sd = NULL, cor = NULL, eta = NULL, cor_scale = c("fisher_z",
    "cor", "logit"))

random_monitor(latent = TRUE, coefficients = FALSE, correlation = TRUE, lkj_primitives = FALSE)

random_new_levels(method = c("error", "zero", "sample"))

random_sd_source(source, shape = c("scalar", "row"), positive = FALSE)

random_variance_allocation(name, terms = NULL, sd = NULL, weights = NULL, parent = NULL, target = c("block",
    "sd_component"), scale = c("total_variance", "mean_variance"), sd_source = NULL,
    inclusion = NULL, gate_action = c("remove", "redistribute"), display_name = name,
    component_names = NULL)

allocation_ref(allocation_name, component)
}
\arguments{
\item{...}{Named random blocks.}
\item{sd}{Scalar prior for the common standard deviation.}
\item{covariance}{A shared declaration applies when the local block omits covariance. Supplying a local random_covariance() replaces the whole shared declaration, including its correlation scale.}
\item{cor}{A correlation prior. Scalar priors supplied to RoBMA default to the Fisher z scale.}
\item{monitor}{Requested monitoring of random quantities.}
\item{new_levels}{Requested handling of new groups.}
\item{allocation}{A variance allocation declaration.}
\item{parameterization}{Requested latent representation.}
\item{eta}{Positive LKJ shape.}
\item{include_correlation, include_primitives}{Request correlation or primitive monitors.}
\item{terms, contrasts}{Term membership and categorical coding.}
\item{sd_source}{External scale declaration.}
\item{structure}{Correlation structure chosen by the random formula.}
\item{cor_scale}{Scale of a supplied scalar prior. Logit maps onto the admissible correlation interval.}
\item{latent, coefficients, correlation, lkj_primitives}{Logical monitoring requests.}
\item{method}{Handling of previously unseen groups.}
\item{source, shape, positive}{Source name, dimension and positivity declaration.}
\item{name, display_name, component_names}{Allocation identifier and optional labels.}
\item{weights}{Concentrations for variance proportions.}
\item{parent}{Optional parent allocation reference.}
\item{target, scale}{Allocation units and variance convention.}
\item{inclusion, gate_action}{Optional switches and handling of disabled components.}
\item{allocation_name, component}{Name and component of a parent allocation.}
}
\value{A declaration to use when constructing a model.}
