\name{quantity_source}
\alias{quantity_source}
\alias{quantity_linear}
\alias{quantity_basis}
\alias{quantity_transform}
\alias{quantity_evaluate}
\title{Resolve and evaluate a scalar quantity on aligned samples}
\description{
Build a projection of jointly bound source columns. Resolution combines
repeated sources before deciding which gates are relevant. Evaluation
preserves the input row order, including repeated source draws.
}
\usage{
quantity_source(id, modifier = NULL, gate = NULL, modifier_law = "unknown")

quantity_linear(terms, weights, offset = 0, event = "any", joint = "unknown")

quantity_basis(terms, basis, event = "term", joint = "unknown")

quantity_transform(plan, transformation)

quantity_evaluate(plan, samples, units = "declared")
}
\arguments{
\item{id}{One source column name.}
\item{modifier}{A finite constant or name of a column of the same sample block.}
\item{gate}{Name of a 0/1 column open at 1, or a list with \code{id},
\code{domain} and \code{open}. Declare all integer states in \code{domain}
and a nonempty subset of those states in \code{open}. For instance,
\code{list(id = "g", domain = 1:2, open = 1)} selects the first branch and
\code{list(id = "g", domain = 1:4, open = c(2, 4))} selects two mixture
components. Without a gate, read the source's inclusion mask.}
\item{modifier_law}{For a column multiplier, \code{"unknown"},
\code{"nonzero"} (certified nonzero) or \code{"gated"} (zero with positive
prior probability). Applied requests refuse gated multipliers.}
\item{terms}{Source names or a list of quantity plans. For a basis change
name each input term.}
\item{weights}{One finite weight per term. Named weights are aligned by term name.}
\item{offset}{A finite constant.}
\item{event}{\code{"any"} or \code{"all"} over uncancelled sources,
\code{list(gate = ...)} or \code{list(source = "id")} for a specific
gate or inclusion mask. The outer event replaces nested events.
For a basis change, \code{"term"} preserves the event of the named
source despite contributions from other terms.}
\item{joint}{Use \code{"continuous"} only if the model establishes
non-atomic outputs within each branch with known states and at least one
active continuous contributor. With \code{"unknown"}, a sum or product of
multiple continuous sources can have unknown point membership.}
\item{basis}{Finite numeric matrix with input term names on columns and
output term names on rows.}
\item{plan}{A quantity plan.}
\item{transformation}{One of \code{"exp"}, \code{"log"} or \code{"tanh"}.
Apply repeatedly to compose final output maps.}
\item{samples}{A \code{bt_samples} projection containing the required columns.}
\item{units}{\code{"declared"} reads coefficients in declared prior units.
\code{"applied"} multiplies each coefficient before combining the terms.
A basis change with modifiers requires applied units.}
}
\details{
Gates identify events and do not zero fitted columns. Inclusion is checked
independently of definedness. An undefined gate yields unknown membership.
For arithmetic and numeric checks a row must define every surviving source
and every multiplier used in the requested units. Structural restrictions
on applied units hold for the whole plan. A numeric zero alone
does not identify a point mass. A constant without an explicit event has
unknown inclusion. This interface describes per-draw point membership.
It does not estimate population atom mass, a prior density or a Jacobian
for a stochastic product. Output maps must follow any linear combination.
Invalid requests, missing sources and unrepresentable products or images
signal conditions inheriting from \code{BayesTools_quantity_error}.
}
\value{
A \code{bt_quantity} plan, or a named list of plans from \code{quantity_basis()}.
Evaluation returns a \code{bt_quantity_result} with \code{values}, the
logical masks \code{included}, \code{defined} and \code{atom}, the
\code{log_abs_jacobian} of output maps only, \code{plan}, \code{units} and
source \code{rows}. Unknown membership and undefined values are \code{NA}.
Undefined draws have missing Jacobians and missing atom membership.
}
