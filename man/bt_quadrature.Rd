\name{bt_quadrature}
\alias{bt_gl_rule}
\alias{bt_beta_quad_nodes}
\alias{bt_exact_sum_prods}
\alias{bt_law_end_asymp}
\title{Shared quadrature and exact-arithmetic primitives}
\description{Reusable numerical primitives shared by downstream packages for
Gauss-Legendre rules on \code{[0, 1]}, endpoint-warped Beta quadrature nodes,
Shewchuk exact inner products, and univariate law endpoint asymptotics.}
\usage{
bt_gl_rule(n)
bt_beta_quad_nodes(A, B, extra = numeric(0), lo = 0, hi = 1, n_gl = 32L,
  probs = c(1e-4, 1e-2, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1 - 1e-4),
  compact = FALSE)
bt_exact_sum_prods(ws, xs)
bt_law_end_asymp(law, side = c("lower", "upper"))
}
\arguments{
\item{n, n_gl}{Positive integer Gauss-Legendre rule order.}
\item{A, B}{Positive Beta shape parameters.}
\item{extra}{Optional extra interior knot locations in \code{(0, 1)}.}
\item{lo, hi}{Integration sub-interval endpoints in \code{[0, 1]}.}
\item{probs}{Quantile probabilities used to anchor quadrature panels.}
\item{compact}{Logical; if \code{TRUE}, omit fine endpoint sub-panels.}
\item{ws, xs}{Numeric vectors of equal length.}
\item{law}{A \code{bt_law} prior object.}
\item{side}{Boundary side, \code{"lower"} or \code{"upper"}.}
}
\value{Rule nodes and weights (with \code{mass_error} reporting the absolute
error \code{|sum(w) - P(lo <= U <= hi)|} for \code{bt_beta_quad_nodes()}),
exact inner product scalar, or leading boundary asymptotic
\code{list(order, log_c)}.}
