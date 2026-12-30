\name{bt_variance_allocation}
\alias{bt_variance_allocation}
\alias{bt_allocation_tree}
\alias{bt_allocation_weights}
\title{Compile an allocation of random-effect variance}
\description{Adds the shares, gates and SDs of \code{\link{random_variance_allocation}()}
declarations to a \code{\link{bt_program}()}, including nested splits.}
\usage{
bt_variance_allocation(program, allocations, blocks, root)
bt_allocation_tree(allocations, blocks)
bt_allocation_weights(law, labels)
}
\arguments{
\item{program}{a \code{\link{bt_program}()}, which receives the coordinates.}
\item{allocations}{one declaration or a list of them.}
\item{blocks}{named list with a character vector for every block of random effects: the
labels of the SDs of its coefficients. Coefficients with one label share their SD.}
\item{root}{function of a declaration without a parent and of a free coordinate name.
It adds the SD that the declaration divides to the program and returns a list with its
\code{node}, the name of a node, optionally \code{relative}, the name of the SD in units of another
parameter or a positive number, and
\code{path}, the labels of the gates that it depends on. All parts of this SD keep any
other elements of the list.}
\item{law}{\code{NULL} for concentrations of one, a Dirichlet prior or its positive
concentrations, one or one per child, optionally named.}
\item{labels}{the children of a split.}
}
\value{A named list with an element for every allocated block: \code{sources}, a list like
that of \code{root} for the SD of every coefficient, and \code{path}, the labels of all gates
that have to be open for the block to vary. Declarations that do not form a tree raise a
\code{BayesTools_allocation_error}.

\code{bt_allocation_tree} checks the declarations without a program and returns the splits
in the order of their visit. Each has its declaration \code{node}, the index of its
\code{parent} or 0, the \code{children} with their \code{terms}, concentrations \code{weights} and
prior \code{inclusion} probabilities of the gated ones, the \code{multiplier} of the variance,
whether it divides the SDs \code{within} a block, and in \code{split} the index of the split
that divides each child further, or 0. \code{bt_allocation_weights} returns the
concentrations in the order of the labels. Only \code{bt_variance_allocation} checks
the public labels and that a split with one component has a gate.}
\seealso{\code{\link{bt_r2_budget}()} for a budget of fixed and random effects.}
\examples{
program <- bt_program()
split <- random_variance_allocation("total", c("study", "lab"),
  sd = prior("normal", list(0, 1), list(0, Inf)), inclusion = list(lab = .5))
parts <- bt_variance_allocation(program, split, list(study = "sd", lab = "sd"),
  function(node, id) list(node = program$primitive(id, node$sd)))
parts$lab$path
names(program$priors)
}
