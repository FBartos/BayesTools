\name{bt_reflect_kde}
\alias{bt_reflect_kde}
\alias{bt_beta_product_log_pdf}
\title{Native bounded KDE and nested Beta-product density kernels}
\description{Shared C++20 density kernels for bounded boundary-reflected Gaussian kernel density estimation and exact log-density evaluation of independent Beta products.}
\usage{
bt_reflect_kde(x, eval_x, bounds = c(-Inf, Inf), bw = NULL)

bt_beta_product_log_pdf(alpha, beta, u, rel_tol = 1e-10, abs_tol = 1e-14,
  log_scale = FALSE)
}
\arguments{
\item{x}{Finite numeric vector of draws.}
\item{eval_x}{Numeric vector of points where the reflected KDE is evaluated.}
\item{bounds}{Length-two numeric vector giving the lower and upper support limits.}
\item{bw}{Optional positive finite Gaussian kernel bandwidth; defaults to \code{stats::bw.nrd0(x)} when \code{NULL}.}
\item{alpha, beta}{Matching vectors of strictly positive Beta shape parameters.}
\item{u}{Numeric vector of evaluation points; values outside \code{(0, 1)} return \code{-Inf} when \code{log_scale = FALSE}, or positive \code{s = -log(u)} values when \code{log_scale = TRUE}.}
\item{rel_tol, abs_tol}{Relative and absolute quadrature tolerances for multi-factor convolutions.}
\item{log_scale}{Logical; if \code{TRUE}, evaluate the log density of \code{S = -log(U)} at \code{u} directly, preserving upper-tail precision near \code{U = 1}.}
}
\value{A numeric vector of KDE values or log densities at the requested evaluation points.}
