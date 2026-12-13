\name{posterior_curve}
\alias{posterior_curve}
\alias{draw_density_curves}
\title{Prepare and draw continuous densities and discrete masses}
\usage{
posterior_curve(draws = numeric(), atoms = NULL, bounds = c(-Inf, Inf),
  n_points = 1000L, density = NULL, transformation = NULL, prior_range = NULL,
  transformation_arguments = NULL, transformation_settings = TRUE,
  range_bounds = NULL)

draw_density_curves(curves, priors = NULL, levels = NULL,
  selected = seq_along(curves), individual = FALSE, plot_type = "base",
  par_name = NULL, dots_prior = list(), ordered = FALSE, share_atoms = TRUE, ...)
}
\arguments{
\item{draws}{Numeric vector of the continuous draws only.}
\item{atoms}{Data frame with numeric columns \code{x} and \code{mass}.}
\item{bounds}{Lower and upper support limits used for KDE reflection.}
\item{range_bounds}{Optional limits on the KDE evaluation grid before
transformation. These limits do not introduce reflection.}
\item{n_points}{Number of evaluation points for KDE or a prior law.}
\item{density}{A precomputed list with \code{x} and \code{y}, a \code{prior_linear_density} with its own atoms, or \code{NULL} for KDE.}
\item{prior_range}{Optional display interval for evaluating a prior law.}
\item{transformation}{Optional named transformation or a list with \code{fun}, \code{inv} and \code{jac}.}
\item{transformation_arguments}{Named arguments for the transformation.}
\item{transformation_settings}{Whether \code{prior_range} is in the displayed
units (the default). Set to \code{FALSE} for the law's original units.}
\item{curves}{List of numerical curves returned by \code{posterior_curve()}.}
\item{priors}{Optional list of matching prior curves.}
\item{levels}{All labels for a factor, in fitted order, or \code{NULL} for a scalar.}
\item{selected}{Fitted level indices corresponding to \code{curves}.}
\item{individual}{Draw separate factor panels.}
\item{plot_type}{Graphics backend, \code{"base"} or \code{"ggplot"}.}
\item{par_name}{Parameter label.}
\item{dots_prior}{Graphical options for prior overlays.}
\item{ordered}{Whether the levels belong to an ordered term. Prior
overlays then default to the posterior level colours and dashed lines.}
\item{share_atoms}{Draw identical point masses once across levels. Set to
\code{FALSE} when each level needs its own point markers, as for marginal means.}
\item{...}{Other graphical options as in \code{\link{plot_posterior}()}.}
}
\value{
\code{posterior_curve()} returns a plain list of coordinates, atoms and
continuous mass. \code{draw_density_curves()} returns a ggplot or a named list of
ggplots for the ggplot backend and invisible NULL for the base backend.
}
\description{
Prepare a numerical curve without mixed posterior objects. Supply
either continuous draws and their probability mass, or a precomputed density
whose heights already include that mass. Atoms are separate in either case.
}
