\name{bt_affine}
\alias{bt_affine}
\alias{bt_add_constants}
\alias{bt_tokens}
\alias{bt_quote_labels}
\alias{bt_hypothesis_error}
\title{Parse an affine hypothesis without evaluating user code}
\description{Separate comparison operators outside quoted labels and selectors.
Resolve scalar arithmetic to named coordinates using domain-supplied functions.}
\usage{
bt_affine(text, resolve, scale = .expression_scale, add = .expression_add,
  calls = character())
bt_tokens(statement, pattern, outside = FALSE, labels = NULL)
bt_quote_labels(text, labels)
bt_hypothesis_error(message)
bt_add_constants(x, y)
}
\arguments{
\item{text, statement}{One character expression or hypothesis.}
\item{x, y}{Numbers to add.}
\item{message}{Character error message for a classed hypothesis statement error.}
\item{resolve}{Function from a label to a list containing a named numeric
vector of weights and a scalar offset.}
\item{scale, add}{Functions for scalar multiplication and addition of
resolved expressions. Domain implementations can preserve extra metadata.}
\item{calls}{Names of function-like parameter labels. Their text goes
to the resolver without evaluation.}
\item{pattern}{Regular expression for the operators.}
\item{outside}{Only split operators outside parentheses.}
\item{labels}{Printed names of the parameters. Those that are not R names, such as
\code{factor(k)[dif: 4]}, are written in backticks where \code{text} contains them.
\code{bt_tokens()} does not split \code{statement} within them.}
}
\value{An affine coordinate list, a list of operators and terms, or the text with quoted names.
\code{bt_add_constants()} returns a sum that is exactly zero if the terms cancel
up to rounding.}
\examples{
bt_tokens("g[a=1] > 0", ">|=")
bt_quote_labels("factor(k)[dif: 4] > 0", "factor(k)[dif: 4]")
bt_affine("2*x - y", function(id) list(weights = setNames(1, id), offset = 0))
}
