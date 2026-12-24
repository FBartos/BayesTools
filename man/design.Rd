\name{bt_design}
\alias{bt_design}
\alias{bt_design_at}
\alias{bt_grid}
\alias{bt_basis}
\alias{bt_original_design}
\alias{bt_term_id}
\alias{bt_term_label}
\alias{contr.orthonormal}
\alias{contr.meandif}
\alias{contr.independent}
\title{Build and reuse a fixed-effect design}
\description{
Resolve the coding of a formula on training data. Reuse its predictor
levels, contrasts, scaling and column order to evaluate new rows or
express fitted coefficients in the original predictor units.
}
\usage{
bt_design(formula, data, prefix = "mu", scale = TRUE, contrast = "meandif",
  formula_parsing = "declared", term_contrasts = NULL, random = FALSE, weights = NULL,
  center = scale)

bt_design_at(design, newdata, average = character())

bt_grid(design, term)

bt_basis(design, partial = FALSE)

bt_original_design(design, data)

bt_term_id(term, prefix = NULL)

bt_term_label(id)

contr.orthonormal(n, contrasts = TRUE)

contr.meandif(n, contrasts = TRUE)

contr.independent(n, contrasts = TRUE)
}
\arguments{
\item{weights}{Optional nonnegative frequencies used for training means
and SDs. The variance divisor is the sum of frequencies minus one.
These weights do not change the likelihood or drop factor levels.}
\item{average}{Factor names whose contrast columns are averaged over all levels.}
\item{formula}{A one-sided formula with an optional intercept, named
predictors and interactions. For example, \code{~ x * g} includes both
main effects and their interaction.}
\item{data}{A training data frame with at least one row. Continuous
predictors must be finite numeric or integer vectors. Factors, characters
and logical vectors are categorical. Supply complete predictor values.}
\item{prefix}{A coefficient name prefix starting with a letter. Names can
contain letters, digits, underscores and periods. The predictor name
\code{intercept} and the interaction separator \code{__xXx__} are reserved.}
\item{formula_parsing}{Use \code{"declared"} for the same factor basis
across terms or \code{"R"} for the indicator and contrast columns of
\code{\link[stats]{model.matrix}}.}
\item{term_contrasts}{Optional named character vector of overrides for
individual R-coded terms. An independent term codes every categorical
axis with indicators.}
\item{random}{Logical. For a random-coefficient design retain one TRUE
column for each logical predictor, including without an intercept.}
\item{scale}{A single logical. If true, divide each continuous predictor by its
sample standard deviation before forming interactions. Each scaled predictor
needs a positive finite standard deviation.}
\item{center}{A single logical. If true, subtract each continuous predictor's
training mean before forming interactions. The default centers the predictors
that are scaled.}
\item{contrast}{A single coding for all categorical predictors or a character
vector naming one coding per categorical predictor. Choices are
\code{"meandif"}, \code{"orthonormal"}, \code{"treatment"} and
\code{"independent"}, or ordered \code{"cumulative"} and
\code{"cumulative_levels"}. See \code{\link{prior_ordered}}.}
\item{design}{A design record returned by \code{bt_design()}.}
\item{partial}{Logical. If true, return only the coefficients that the design
has, without the shifts of terms that the formula omits. For example, the
group-level slopes of \code{(0 + x | g)} without the shift of the group means.}
\item{newdata}{A data frame with the recorded predictor columns. Extra
columns are ignored. Categorical labels must belong to the recorded levels.
A predictor-free design needs only the requested number of rows.}
\item{term}{A term label from \code{design$terms}, such as \code{"g"},
\code{"x:g"} or \code{"intercept"}.}
\item{id}{Character vector of encoded term or coefficient identifiers.}
\item{n}{A level count (at least one for \code{contr.independent}, at least
two for \code{contr.orthonormal} and \code{contr.meandif}), or a vector of
factor levels.}
\item{contrasts}{Logical. When \code{FALSE}, return the identity indicator matrix.}
}
\details{
The design uses declared contrasts throughout. Omitting an intercept or a
main effect leaves the coding of a factor unchanged. The mean-difference
coding divides an orthonormal Helmert basis by \eqn{\sqrt{1-1/k}} for
\eqn{k} levels, giving unit row norms. The first and second levels of a
binary factor have codes \eqn{-1} and \eqn{1}. Treatment coding uses the
first level as the reference. Independent coding uses one indicator per
level. All other codings require at least two levels. The design keeps
declared factor levels, including unused levels, and uses the order of
\code{factor()} for character and logical predictors.

Use plain column names and compute transformations in the data before
building the design. Formula functions, offsets, response terms and
random effects are unsupported. The formula expression is retained without
its calling environment. Prediction uses the resolved columns, so changes
to the original data or global contrast settings cannot affect the result.

With \code{formula_parsing = "R"}, the first factor in an intercept-free
formula uses indicators. Omitted lower-order terms can require the same
axis to use several bases in one formula. For example, \code{~ g + g:x}
uses contrasts for \code{g} and one slope per level for \code{g:x}.
The training matrix is checked against R's term assignments. Subsequent
rows use the frozen column map. Standardized logical predictors in
fixed formulas use numeric zero and one. Convert unstandardized logical
predictors to factors when R would expand them to indicators.

The coefficient map expands each standardized product algebraically,
independently of the rank of the training matrix. For example, centering a
slope shifts the intercept, and centering a numeric predictor crossed with
a factor shifts the factor coefficients. A complete set of independent
level indicators can absorb a missing common shift. Otherwise, when a
centered slope induces a constant in a model without a fitted intercept,
the last row of \code{bt_basis()} represents that derived intercept. Append
a column of ones to the original-unit design to evaluate those coefficients.
Unresolved shifts into other missing terms, such as a factor main effect
in \code{~ x:g}, raise a \code{BayesTools_design_basis_unavailable} error.
Prediction on the fitted basis remains available. The map does not multiply coefficients by
any model-specific scale.
}
\value{
\code{bt_design()} returns a locked \code{bt_design} record. Its
\code{matrix} has one row per training row and one column per coefficient.
The character vectors \code{ids} and \code{terms} identify each column and
its term. Multiple columns of a term receive one-based suffixes such as
\code{mu_g[1]}. Interaction IDs use \code{__xXx__} between predictor names.
The record also stores the \code{formula}, \code{prefix}, \code{variables},
\code{levels}, \code{contrast} names, \code{contrasts} matrices, training
\code{means} and \code{sds}, applied \code{center} and \code{scale}, and
the integer coordinate layout \code{columns}. The \code{coding} field
records the parser. The \code{term_contrast} list identifies the effective
basis for each categorical axis of each term. R-coded designs retain
\code{raw_column_names} and the promoted indicator axes in \code{promoted}.

\code{bt_design_at()} returns a numeric matrix in the same column order.
\code{bt_grid()} returns a predictor data frame varying the selected
factors over their levels and selected continuous predictors over their
training mean and one standard deviation either side. Other predictors
take their first level or training mean. A numeric grid requires distinct
finite settings.

\code{bt_basis()} returns a numeric matrix with output coefficient
IDs on the rows and fitted IDs on the columns. For a fitted coefficient
column vector \code{b}, the original-unit vector is
\code{bt_basis(design) \%*\% b}.

\code{bt_original_design()} takes a design and its training
\code{data} and returns a list with the unscaled \code{design} and the
\code{basis} to its coefficients. It adds the intercept and the lower-order terms
that a formula such as \code{~ x:z} omits but the centering of its predictors
induces, where \code{bt_basis()} has no result or an additional row. The fitted
model keeps its coefficients. Data that do not reproduce the design are refused.
}
\examples{
d <- data.frame(x = c(1, 3, 5, 7), g = factor(c("a", "b", "b", "a")))
design <- bt_design(~ x * g, d)
bt_design_at(design, bt_grid(design, "g"))
raw <- bt_design(~ x * g, d, scale = FALSE)
all.equal(raw$matrix \%*\% bt_basis(design), design$matrix)
}
