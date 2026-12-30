\name{bt_design}
\alias{bt_design}
\alias{bt_design_at}
\alias{bt_grid}
\alias{bt_basis}
\alias{bt_original_design}
\alias{bt_reference_zero}
\alias{bt_formula_axes}
\alias{bt_expand_smooths}
\alias{bt_match_terms}
\alias{bt_term_id}
\alias{bt_term_label}
\alias{contr.orthonormal}
\alias{contr.meandif}
\alias{contr.independent}
\alias{contr.cumulative}
\alias{contr.monotonic}
\title{Build and reuse a fixed-effect design}
\description{
Resolve the coding of a formula on training data. Reuse its predictor
levels, contrasts, scaling and column order to evaluate new rows or
express fitted coefficients in the original predictor units.
}
\usage{
bt_design(formula, data, prefix = "mu", scale = TRUE, contrast = "meandif",
  formula_parsing = "declared", term_contrasts = NULL, random = FALSE, weights = NULL,
  center = scale, logical_factors = FALSE)

bt_design_at(design, newdata, average = character())

bt_grid(design, term)

bt_basis(design)

bt_original_design(design, data)

bt_reference_zero(design)

bt_formula_axes(formula, data = NULL, columns = names(data))
bt_expand_smooths(formula)

bt_match_terms(terms, known)

bt_term_id(term, prefix = NULL)

bt_term_label(id)

contr.orthonormal(n, contrasts = TRUE)

contr.meandif(n, contrasts = TRUE)

contr.independent(n, contrasts = TRUE)

contr.cumulative(n, contrasts = TRUE)

contr.monotonic(n, contrasts = TRUE)
}
\arguments{
\item{weights}{Optional nonnegative frequencies used for training means
and SDs. The variance divisor is the sum of frequencies minus one.
These weights do not change the likelihood or drop factor levels.}
\item{average}{Factor names whose contrast columns are averaged over all levels.}
\item{formula}{A one-sided formula with an optional intercept, predictors
and interactions. For example, \code{~ x * g} includes both main effects
and their interaction. A predictor is a data column or a function of data
columns such as \code{log(x)} or \code{poly(x, 2)}, see Details.}
\item{data}{A training data frame with at least one row. Continuous
predictors must be finite numeric or integer vectors. Factors, characters
and logical vectors are categorical. Supply complete predictor values.
\code{bt_formula_axes()} reads only the formula without data.}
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
that are scaled. \code{"columns"} instead subtracts the training mean of every
column of the design, also those of factors and interactions, but not those of
splines. The intercept is then the linear predictor at these means, as in the
brms package. It needs an intercept in the formula.}
\item{logical_factors}{A single logical. If true, code logical predictors as
factors in every design. By default, they enter fixed designs with
\code{formula_parsing = "R"} and scaling as zero and one.}
\item{columns}{Names of the data columns, if known. A call that reads
another name is refused.}
\item{contrast}{A single coding for all categorical predictors or a character
vector naming one coding per categorical predictor. Choices are
\code{"meandif"}, \code{"orthonormal"}, \code{"treatment"} and
\code{"independent"}, or ordered \code{"cumulative"} and
\code{"cumulative_levels"}. See \code{\link{prior_ordered}}.}
\item{design}{A design record returned by \code{bt_design()}.}
\item{newdata}{A data frame with the data columns in \code{design$inputs}. Extra
columns are ignored. Categorical labels must belong to the recorded levels.
A predictor-free design needs only the requested number of rows.}
\item{term}{A term label from \code{design$terms}, such as \code{"g"},
\code{"x:g"} or \code{"intercept"}.}
\item{terms, known}{Term labels as a user wrote them, and the labels to match.}
\item{id}{Character vector of encoded term or coefficient identifiers.}
\item{n}{A level count (at least one for \code{contr.independent} and
\code{contr.monotonic}, at least two for the others), or a vector of
factor levels.}
\item{contrasts}{Logical. When \code{FALSE}, return the identity indicator matrix.}
}
\details{
A penalized spline \code{s(x)} of the package \pkg{mgcv}, with optional
constants \code{k}, \code{bs} and \code{m}, stands for two terms.
\code{linear(s(x))} is the part of the spline without a penalty, by default a
straight line, and \code{smooth(s(x))} the deviation from it, whose columns are
orthogonal to the straight line over the observations in \code{data} with their \code{weights}. With
\code{formula_parsing = "R"}, they are those of \pkg{mgcv} and \pkg{brms}, which include a
straight line with most of their variance. The columns are
scaled so that the penalty is the sum of the squared coefficients. A sample of
normal coefficients with one standard deviation,
\code{prior_regularized("ridge", scale)}, is thus the prior of the smooth
as a mixed model. Its columns are not standardized. A formula can also have one of the parts, as
\code{x + smooth(s(x))}. \code{bt_expand_smooths()} writes both parts of
every \code{s()} in a formula.

The design uses declared contrasts throughout. Omitting an intercept or a
main effect leaves the coding of a factor unchanged. With treatment coding
this fixes a coefficient of the reference level at zero. For example,
\code{~ f + f:x} has no slope of \code{x} for the first level of \code{f}.
\code{bt_reference_zero()} lists these coefficients. The mean-difference
coding divides an orthonormal Helmert basis by \eqn{\sqrt{1-1/k}} for
\eqn{k} levels, giving unit row norms. The first and second levels of a
binary factor have codes \eqn{-1} and \eqn{1}. Treatment coding uses the
first level as the reference. Independent coding uses one indicator per
level. All other codings require at least two levels. The design keeps
declared factor levels, including unused levels, and uses the order of
\code{factor()} for character and logical predictors.

A predictor can be a call to the arithmetic and comparison operators,
\code{round()}, \code{floor()}, \code{ceiling()}, \code{I()}, \code{log()}, \code{log2()},
\code{log10()}, \code{log1p()}, \code{exp()}, \code{expm1()},
\code{sqrt()}, \code{abs()}, \code{sign()}, the trigonometric and
hyperbolic functions, \code{plogis()}, \code{qlogis()}, \code{pnorm()},
\code{qnorm()}, \code{pmin()}, \code{pmax()}, \code{ifelse()},
\code{cut()} with break points, \code{factor()}, \code{as.factor()},
\code{scale()}, \code{poly()}, and \code{ns()} and \code{bs()} of the
\pkg{splines} package. The calls read data columns, constants and,
unless the data have a column of this name, \code{pi}, \code{T} and \code{F}. They do not read
variables of the calling environment. As in \code{\link[stats]{lm}}, use
\code{I(x^2)} for a power, because \code{x^2} equals \code{x} in a formula.
Compute other functions in the data before building the design.

Each distinct call is a predictor of its own. It is evaluated on the
original values, and its result is then centered and scaled like a data
column. All quantities that depend on more than one row keep their training
values for new data: the types and levels of the columns, the coefficients of \code{poly()}, the knots of \code{ns()} and \code{bs()}, the center and scale
of \code{scale()}, the levels of \code{factor()} and the values of
\code{mean()}, \code{median()}, \code{sd()}, \code{min()}, \code{max()} and
\code{quantile()}. A call without a finite value in any row is refused.

\code{poly(x, k)} is one term with \code{k} coefficients, which share a prior
declaration and a gate. Each of its columns is centered and scaled. So are
the splines \code{ns(x, k)} and \code{bs(x, k)}, without the prefix
\code{splines::}. These functions ignore \code{weights}, as in \code{\link[stats]{lm}}. With an
intercept, the columns of \code{poly(x, 2)} span those of \code{x + I(x^2)}, but do not
depend on the origin of \code{x}. \code{I((x - mean(x))^2)} is a centered
square.

Offsets, response terms and random effects are not part of a design. The
formula expression is retained without its calling environment. Prediction
uses the resolved columns, so changes to the original data or global
contrast settings cannot affect the result.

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
the integer coordinate layout \code{columns}. The columns of each numeric
predictor in \code{numeric} name the elements of \code{means}, \code{sds},
\code{center} and \code{scale}. \code{sources} lists the data columns that
each term comes from, \code{inputs} those of the whole design, and
\code{transforms} the predictors that are calls. \code{references} has the
levels, or the mean, SD and range, of the data columns that calls read. The \code{coding} field
records the parser. The \code{term_contrast} list identifies the effective
basis for each categorical axis of each term. R-coded designs retain
\code{raw_column_names} and the promoted indicator axes in \code{promoted}.

The \code{contr} functions return contrast matrices with one row per level.
\code{contr.cumulative()} has one column for each step between neighboring
levels, the coding \code{"cumulative"}, so that the first level is zero.
\code{contr.monotonic()} has a column for the first level too, the coding
\code{"cumulative_levels"}.

\code{bt_design_at()} returns a numeric matrix in the same column order.
\code{bt_grid()} returns a predictor data frame varying the selected
factors over their levels and selected continuous predictors over their
training mean and one standard deviation either side. Other predictors
take their first level or training mean. It varies the data columns of a
predictor that is a call, within the range of the training data. A numeric grid requires distinct
finite settings.

\code{bt_formula_axes()} returns a list with one element per predictor of
the formula, with its data columns \code{sources}, whether it is
\code{categorical}, and its number of numeric \code{columns} or levels. The
latter two are missing without data. \code{bt_match_terms()} returns the
labels in \code{known} that name the same term up to spaces and the order of
an interaction, and other labels unchanged.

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
curve <- bt_design(~ poly(x, 2) + log(x), d)
bt_design_at(curve, data.frame(x = 4))
all.equal(raw$matrix \%*\% bt_basis(design), design$matrix)
}
