\name{bt_prepare_plot}
\alias{bt_prepare_plot}
\alias{bt_draw_plot}
\title{Prepare a detached domain plot and render it separately}
\description{Dispatch on a model to prepare its domain panel without a
graphics device. Save or transfer the panel, then dispatch on the panel
to render it without the original model. Load the domain package in the
receiving session to register its methods.}
\usage{
bt_prepare_plot(object, ...)
bt_draw_plot(data, plot_type = "base", ...)
}
\arguments{
\item{object}{A fitted model or a supported derived quantity.}
\item{data}{The prepared domain panel.}
\item{plot_type}{Renderer selected by the domain method.}
\item{...}{Domain-specific choices, such as a parameter or an axis label.}
}
\value{Preparation returns a serializable panel. Drawing produces base
graphics or returns the requested plot object. Unregistered object
classes signal \code{BayesTools_plot_method}.}
