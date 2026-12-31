#' Kitchen rolls and personality scores
#'
#' Students completed a personality questionnaire while rotating a kitchen
#' roll clockwise or counterclockwise in the replication study by
#' \insertCite{wagenmakers2015turning;textual}{BayesTools}.
#' The [original data](https://osf.io/uszvx/) are available on OSF.
#'
#' @name kitchen_rolls
#' @aliases NULL kitchen_rolls
#' @docType data
#' @usage kitchen_rolls
#' @format A data frame with 102 observations and two columns.
#' \describe{
#'   \item{\code{rotation}}{Direction of rotation, \code{"clock"} or \code{"counter"}.}
#'   \item{\code{mean_NEO}}{Mean NEO PI-R score.}
#' }
#' @returns A data frame.
#' @references
#' \insertAllCited{}
#' @keywords datasets
NULL

# Literal empirical calibration data from BayesTools c076dc2c. A row is
# one Cochrane field. Four columns per metric come in this order:
# effect t scale, effect df, heterogeneity shape and scale. For risk
# differences the final pair gives the half-Normal mean and SD instead.
# NA pairs mark missing evidence and must never select a pooled substitute.
.medicine <- local({
  table <- rbind(
    "Acute Respiratory Infections" = c(0.38, 5, 1.73, 0.46,  0.48, 3, 1.67, 0.45,  0.27, 3, 1.58, 0.25,  0.012, 1, 0, 0.102,  NA, NA, NA, NA),
    "Airways" = c(0.38, 6, 2.02, 0.28,  0.37, 2, 1.35, 0.27,  0.25, 3, 1.36, 0.15,  0.005, 1, 0, 0.099,  NA, NA, NA, NA),
    "Anaesthesia" = c(0.55, 4, 1.62, 0.64,  0.79, 6, 2.12, 0.86,  0.45, 5, 1.21, 0.21,  0.020, 1, 0, 0.108,  NA, NA, NA, NA),
    "Back and Neck" = c(0.37, 5, 1.75, 0.57,  0.62, 4, 1.84, 0.68,  0.34, 3, 1.52, 0.22,  0.056, 2, 0, 0.102,  NA, NA, NA, NA),
    "Bone, Joint and Muscle Trauma" = c(0.40, 5, 1.52, 0.28,  0.44, 2, 1.01, 0.36,  0.26, 2, 0.97, 0.14,  0.014, 1, 0, 0.119,  NA, NA, NA, NA),
    "Breast Cancer" = c(NA, NA, NA, NA,  0.39, 3, 1.59, 0.48,  0.21, 3, 1.49, 0.24,  0.049, 2, 0, 0.118,  NA, NA, NA, NA),
    "Childhood Cancer" = c(NA, NA, NA, NA,  0.47, 4, NA, NA,  0.28, 3, NA, NA,  0.021, 1, NA, NA,  NA, NA, NA, NA),
    "Colorectal" = c(0.51, 5, 1.64, 0.56,  0.65, 4, 1.71, 0.60,  0.38, 4, 1.42, 0.27,  0.010, 1, 0, 0.096,  NA, NA, NA, NA),
    "Common Mental Disorders" = c(0.55, 5, 1.62, 0.45,  0.54, 4, 1.63, 0.45,  0.29, 3, 1.43, 0.20,  0.051, 1, 0, 0.108,  NA, NA, NA, NA),
    "Consumers and Communication" = c(0.40, 5, 1.56, 0.14,  0.48, 4, 2.37, 0.86,  0.13, 2, 1.48, 0.14,  0.063, 2, 0, 0.103,  NA, NA, NA, NA),
    "Cystic Fibrosis and Genetic Disorders" = c(0.47, 5, 1.70, 0.45,  0.40, 3, 1.82, 0.58,  0.21, 2, 1.71, 0.24,  0.015, 1, 0, 0.092,  NA, NA, NA, NA),
    "Dementia and Cognitive Improvement" = c(0.45, 5, 1.71, 0.44,  0.49, 4, 1.28, 0.25,  0.29, 3, 1.53, 0.19,  0.017, 1, 0, 0.092,  NA, NA, NA, NA),
    "Developmental, Psychosocial and Learning Problems" = c(0.18, 5, 1.43, 0.12,  0.83, 5, 1.83, 0.82,  0.39, 3, 0.97, 0.11,  0.082, 2, 0, 0.132,  NA, NA, NA, NA),
    "Drugs and Alcohol" = c(0.33, 5, 1.89, 0.28,  0.44, 4, 1.59, 0.42,  0.22, 4, 1.58, 0.20,  0.025, 1, 0, 0.101,  NA, NA, NA, NA),
    "Effective Practice and Organisation of Care" = c(0.39, 5, 1.71, 0.35,  0.51, 4, 1.90, 0.68,  0.30, 4, 1.40, 0.24,  0.056, 2, 0, 0.106,  NA, NA, NA, NA),
    "Emergency and Critical Care" = c(0.39, 5, 1.62, 0.29,  0.35, 3, 1.46, 0.34,  0.19, 2, 1.65, 0.25,  0.019, 1, 0, 0.068,  NA, NA, NA, NA),
    "ENT" = c(0.43, 5, 1.85, 0.48,  0.81, 4, 1.73, 0.71,  0.40, 4, 1.50, 0.24,  0.042, 1, 0, 0.123,  NA, NA, NA, NA),
    "Epilepsy" = c(NA, NA, NA, NA,  0.88, 6, 1.71, 0.43,  0.58, 5, 1.74, 0.27,  0.047, 2, 0, 0.086,  NA, NA, NA, NA),
    "Eyes and Vision" = c(0.40, 6, 1.86, 0.41,  0.77, 5, 2.09, 0.94,  0.34, 4, 1.60, 0.26,  0.041, 1, 0, 0.112,  NA, NA, NA, NA),
    "Fertility Regulation" = c(NA, NA, NA, NA,  0.46, 5, 2.21, 0.71,  0.34, 4, 1.59, 0.31,  0.014, 1, 0, 0.082,  NA, NA, NA, NA),
    "Gut" = c(NA, NA, NA, NA,  0.63, 5, 1.94, 0.62,  0.40, 4, 1.69, 0.29,  0.047, 2, 0, 0.090,  NA, NA, NA, NA),
    "Gynaecological, Neuro-oncology and Orphan Cancer" = c(0.45, 5, 1.67, 0.46,  0.53, 4, 1.80, 0.56,  0.35, 4, 1.43, 0.25,  0.024, 1, 0, 0.103,  NA, NA, NA, NA),
    "Gynaecology and Fertility" = c(0.38, 5, 1.78, 0.46,  0.40, 2, 1.24, 0.28,  0.25, 2, 1.29, 0.16,  0.021, 1, 0, 0.086,  NA, NA, NA, NA),
    "Haematology" = c(NA, NA, NA, NA,  0.57, 4, 2.91, 0.66,  0.31, 3, 1.22, 0.11,  0.047, 1, 0, 0.089,  NA, NA, NA, NA),
    "Heart" = c(0.42, 5, 1.83, 0.47,  0.20, 2, 1.64, 0.29,  0.17, 3, 1.96, 0.24,  0.005, 1, 0, 0.070,  NA, NA, NA, NA),
    "Heart; Vascular" = c(NA, NA, NA, NA,  0.95, 4, 1.64, 0.83,  0.39, 3, 1.62, 0.25,  0.083, 1, 0, 0.116,  NA, NA, NA, NA),
    "Hepato-Biliary" = c(0.60, 4, 1.56, 0.58,  0.43, 3, 1.58, 0.40,  0.23, 3, 1.44, 0.19,  0.014, 1, 0, 0.093,  NA, NA, NA, NA),
    "HIV/AIDS" = c(0.43, 5, 1.73, 0.44,  0.32, 4, 1.76, 0.36,  0.21, 3, 1.66, 0.23,  0.018, 2, 0, 0.097,  NA, NA, NA, NA),
    "Hypertension" = c(0.48, 3, 2.01, 0.38,  0.28, 5, 1.25, 0.10,  0.25, 4, 1.48, 0.11,  0.006, 2, 0, 0.059,  NA, NA, NA, NA),
    "Incontinence" = c(0.33, 6, 1.64, 0.36,  0.75, 3, 2.07, 1.09,  0.39, 3, 1.53, 0.33,  0.060, 2, 0, 0.125,  NA, NA, NA, NA),
    "Infectious Diseases" = c(0.59, 2, 1.28, 0.44,  0.66, 3, 2.08, 0.86,  0.41, 3, 1.30, 0.27,  0.019, 1, 0, 0.098,  NA, NA, NA, NA),
    "Inflammatory Bowel Disease" = c(0.40, 5, 1.76, 0.39,  NA, NA, NA, NA,  NA, NA, NA, NA,  NA, NA, NA, NA,  NA, NA, NA, NA),
    "Injuries" = c(0.35, 5, 1.80, 0.34,  0.60, 4, 1.52, 0.49,  0.27, 4, 1.46, 0.19,  0.010, 1, 0, 0.137,  NA, NA, NA, NA),
    "Kidney and Transplant" = c(0.54, 5, 1.72, 0.53,  0.53, 4, 1.68, 0.44,  0.35, 4, 1.51, 0.23,  0.028, 1, 0, 0.089,  NA, NA, NA, NA),
    "Lung Cancer" = c(NA, NA, NA, NA,  0.61, 5, 2.04, 0.68,  0.38, 4, 1.49, 0.26,  0.057, 2, 0, 0.116,  NA, NA, NA, NA),
    "Metabolic and Endocrine Disorders" = c(0.43, 5, 1.71, 0.37,  0.29, 2, 0.92, 0.11,  0.13, 1, 1.55, 0.19,  0.003, 1, 0, 0.091,  NA, NA, NA, NA),
    "Methodology" = c(0.49, 5, 1.72, 0.51,  0.60, 5, 2.04, 0.50,  0.27, 5, 1.74, 0.23,  0.097, 2, 0, 0.102,  NA, NA, NA, NA),
    "Movement Disorders" = c(0.42, 5, 1.88, 0.33,  0.73, 5, 2.14, 0.64,  0.46, 4, 1.54, 0.24,  0.055, 2, 0, 0.071,  NA, NA, NA, NA),
    "Multiple Sclerosis and Rare Diseases of the CNS" = c(NA, NA, NA, NA,  0.76, 4, 2.09, 0.71,  0.44, 3, 1.58, 0.35,  0.067, 2, 0, 0.101,  NA, NA, NA, NA),
    "Musculoskeletal" = c(0.45, 6, 1.87, 0.38,  0.59, 4, 1.76, 0.59,  0.33, 3, 1.54, 0.31,  0.010, 1, 0, 0.109,  NA, NA, NA, NA),
    "Neonatal" = c(0.42, 5, 1.68, 0.38,  0.29, 3, 1.80, 0.42,  0.18, 3, 1.89, 0.30,  0.022, 1, 0, 0.088,  NA, NA, NA, NA),
    "Neuromuscular" = c(NA, NA, NA, NA,  0.70, 5, 1.74, 0.49,  0.41, 4, 1.44, 0.15,  0.034, 1, 0, 0.075,  NA, NA, NA, NA),
    "Oral Health" = c(0.51, 5, 1.79, 0.28,  1.13, 4, 1.85, 0.70,  0.55, 4, 1.50, 0.37,  0.030, 1, 0, 0.121,  NA, NA, NA, NA),
    "Pain, Palliative and Supportive Care" = c(0.43, 5, 1.69, 0.42,  1.00, 7, 1.50, 0.40,  0.59, 5, 1.98, 0.39,  0.111, 2, 0, 0.106,  NA, NA, NA, NA),
    "Pregnancy and Childbirth" = c(0.33, 5, 1.86, 0.32,  0.38, 2, 1.73, 0.47,  0.24, 2, 1.40, 0.21,  0.012, 1, 0, 0.082,  NA, NA, NA, NA),
    "Public Health" = c(0.33, 5, 1.76, 0.23,  NA, NA, NA, NA,  NA, NA, NA, NA,  NA, NA, NA, NA,  NA, NA, NA, NA),
    "Schizophrenia" = c(0.29, 4, 1.60, 0.27,  0.58, 4, 1.92, 0.69,  0.33, 3, 1.47, 0.26,  0.028, 1, 0, 0.102,  NA, NA, NA, NA),
    "Sexually Transmitted Infections" = c(0.42, 5, 1.70, 0.59,  0.61, 2, 1.72, 0.47,  0.39, 3, 1.43, 0.21,  0.035, 1, 0, 0.117,  NA, NA, NA, NA),
    "Skin" = c(0.48, 5, 1.64, 0.51,  0.81, 2, 1.64, 0.49,  0.41, 1, 1.49, 0.23,  0.033, 1, 0, 0.123,  NA, NA, NA, NA),
    "Stroke" = c(0.48, 5, 1.71, 0.40,  0.22, 2, 1.36, 0.21,  0.13, 2, 1.52, 0.15,  0.014, 1, 0, 0.060,  NA, NA, NA, NA),
    "Tobacco Addiction" = c(0.44, 4, 1.73, 0.42,  0.49, 5, 2.51, 0.63,  0.36, 5, 2.02, 0.36,  0.042, 2, 0, 0.065,  NA, NA, NA, NA),
    "Upper GI and Pancreatic Diseases" = c(0.45, 5, 1.76, 0.38,  NA, NA, NA, NA,  NA, NA, NA, NA,  NA, NA, NA, NA,  NA, NA, NA, NA),
    "Urology" = c(0.44, 5, 1.73, 0.45,  0.82, 5, 1.72, 0.50,  0.44, 3, 1.37, 0.18,  0.041, 1, 0, 0.102,  NA, NA, NA, NA),
    "Vascular" = c(0.46, 5, 1.66, 0.50,  0.68, 5, 1.70, 0.45,  0.43, 5, 1.26, 0.19,  0.012, 1, 0, 0.119,  NA, NA, NA, NA),
    "Work" = c(0.42, 5, 1.76, 0.39,  0.59, 4, 1.79, 0.73,  0.23, 3, 1.50, 0.26,  0.062, 2, 0, 0.123,  NA, NA, NA, NA),
    "Wounds" = c(0.56, 5, 1.54, 0.41,  0.60, 4, 2.16, 0.86,  0.37, 4, 1.63, 0.38,  0.012, 1, 0, 0.088,  NA, NA, NA, NA),
    "Cochrane" = c(0.43, 5, 1.71, 0.40,  0.58, 4, 1.77, 0.55,  0.32, 3, 1.51, 0.23,  0.034, 1, 0, 0.099,  0.13, 2, 2.42, 0.30)
  )
  metrics <- c("smd", "logor", "logrr", "rd", "loghr")
  array(table, c(nrow(table), 4L, length(metrics)),
        dimnames = list(rownames(table), c("scale", "df", "shape", "spread"), metrics))
})

#' Names of medical fields in the Cochrane database of systematic reviews
#'
#' The union of the names available to [prior_informed()] across effect
#' measures and parameters. The list includes `"Cochrane"` for the pooled
#' calibration.
#'
#' @returns A character vector.
#' @examples
#' print(prior_informed_medicine_names)
#' @seealso [prior_informed()]
prior_informed_medicine_names <- dimnames(.medicine)[[1L]]

.informed_key <- function(x) gsub("[.,;/_ -]", "", tolower(x))

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Calibrated effect and heterogeneity priors
#'
#' Retrieves the scalar calibration named in the informed prior help.
#'
#' @section Model and estimand of a prior conditional on field and measure:
#' The target is the stored prior for a meta-analytic effect \eqn{\delta}
#' or between-study SD \eqn{\tau} on the specified measure. Medicine uses
#' the Cochrane calibrations of Bartos and colleagues for standardized
#' differences or binary and time-to-event outcomes. Psychology uses
#' the van Erp heterogeneity or Oosterwijk effect calibration.
#'
#' @section Derivation:
#' 1. For medicine select `row` by `name` and `type`. With entries
#'    \eqn{(s,\nu,a,b)} in order, the effect is \eqn{\delta=sT_\nu}
#'    for a standard Student variable. For risk differences the
#'    heterogeneity law is \eqn{N(a,b^2)} conditioned on nonnegative
#'    values. Otherwise \eqn{1/\tau\sim\mathrm{Gamma}(a,\mathrm{rate}=b)}.
#' 2. For psychology use \eqn{1/\tau\sim\mathrm{Gamma}(1,\mathrm{rate}=0.15)}
#'    or the law of \eqn{0.35+0.102T_3} conditional on being positive.
#'    `prior()` supplies the corresponding truncation normalizer.
#' 3. Record the canonical role, metric, source key and revision in
#'    `provenance`. The lookup does not estimate parameters from new data.
#'
#' @section What must not change:
#' Medicine uses the requested metric and role. A psychology name fixes
#' both the SMD metric and the role, overriding `type` and `parameter`.
#' Missing calibrations cannot be replaced by pooled estimates.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-informed.R`
#'
#' @param name Field, pooled calibration or psychology name.
#' @param parameter Effect or heterogeneity for medicine.
#' @param type Medical effect measure.
#' @return A scalar law with calibration provenance.
#' @name prior_informed
#' @noRd
NULL

#' Create an informed prior from medical or psychological research
#'
#' Retrieve a prior for an effect or between-study heterogeneity. Use
#' [plot.bt_law()] to inspect the distribution.
#'
#' @param name A medical subfield from [prior_informed_medicine_names],
#'   `"Cochrane"` for the pooled calibration, `"van Erp"` or `"Oosterwijk"`.
#' @param parameter For medicine, specify `"effect"` or `"heterogeneity"`.
#'   Each psychology name determines the parameter and measure.
#' @param type Medical effect measure. Use `"smd"` for standardized mean
#'   differences, `"logOR"` for log odds ratios, `"logRR"` for log risk ratios,
#'   `"RD"` for risk differences or `"logHR"` for log hazard ratios.
#'
#' @details
#' The medical calibrations use the Cochrane database of systematic
#' reviews. They cover continuous outcomes (standardized mean differences),
#' binary outcomes (log odds ratios, log risk ratios and risk differences)
#' and time to event outcomes (log hazard ratios). The calibrations follow
#' \insertCite{bartos2021bayesian,bartos2023empirical}{BayesTools}.
#' Effect priors use centered Student distributions. Heterogeneity priors
#' use inverse gamma distributions, except for risk differences, which use
#' half-normal laws. Only the pooled calibration covers log hazard ratios.
#' Availability can differ by parameter within a measure. For example,
#' Childhood Cancer has a log odds ratio effect prior but no corresponding
#' heterogeneity prior. An unavailable calibration raises
#' `BayesTools_informed_unavailable`.
#'
#' For standardized mean differences, `"van Erp"` gives the heterogeneity
#' prior of \insertCite{erp2017estimates;textual}{BayesTools}.
#' `"Oosterwijk"` gives the positive effect prior elicited for social
#' psychology \insertCite{gronau2017bayesian}{BayesTools}. The former is
#' inverse gamma with shape 1 and scale 0.15. The latter is a Student t
#' with location 0.35, scale 0.102 and three degrees of freedom,
#' truncated below at zero.
#'
#' @returns A `bt_law` with a `provenance` attribute recording the bibliographic
#' key (`source`), `field`, canonical `name`, metric (`type`),
#' `parameter` and calibration `revision`.
#' @references
#' \insertAllCited{}
#' @seealso [prior()], [prior_informed_medicine_names]
#' @examples
#' p1 <- prior_informed("Oosterwijk")
#' plot(p1)
#'
#' p2 <- prior_informed("Oral Health", parameter = "effect", type = "smd")
#' print(p2)
#'
#' airways <- prior_informed("Airways", "effect")
#' bt_quantile(airways, c(.025, .975))
#' prior_informed("van Erp")
prior_informed <- function(name, parameter = NULL, type = "smd") {
  scalar <- function(x) is.character(x) && is.null(dim(x)) && length(x) == 1L &&
    !is.na(x) && nzchar(.informed_key(x))
  if (!scalar(name) || (!is.null(parameter) && !scalar(parameter)) || (!is.null(type) && !scalar(type))) {
    .law_error("Supply one informed prior name, parameter and measure.")
  }
  key <- .informed_key(name)
  if (key %in% c("vanerp", "oosterwijk")) {
    field <- "psychology"
    type <- "smd"
    if (key == "vanerp") {
      name <- "van Erp"
      source <- "erp2017estimates"
      parameter <- "heterogeneity"
      law <- prior("invgamma", list(shape = 1, scale = .15))
    } else {
      name <- "Oosterwijk"
      source <- "gronau2017bayesian"
      parameter <- "effect"
      law <- prior("t", list(location = .35, scale = .102, df = 3), list(lower = 0))
    }
  } else {
    field <- "medicine"
    i <- match(key, .informed_key(prior_informed_medicine_names))
    if (is.na(i)) .law_error("Unknown informed prior. See prior_informed_medicine_names.")
    name <- prior_informed_medicine_names[i]
    type <- if (is.null(type)) "smd" else .informed_key(type)
    if (!type %in% dimnames(.medicine)[[3L]]) {
      .law_error("Use smd, logOR, logRR, RD or logHR for medicine.")
    }
    if (is.null(parameter)) .law_error("Specify the 'parameter' argument for a medicine prior.")
    parameter <- .informed_key(parameter)
    if (!parameter %in% c("effect", "heterogeneity")) .law_error("Specify effect or heterogeneity.")
    row <- .medicine[i, , type]
    source <- if (type == "smd") "bartos2021bayesian" else "bartos2023empirical"
    effect <- parameter == "effect"
    if (is.na(row[[if (effect) "scale" else "spread"]])) {
      .law_error(paste("No calibrated", parameter, "prior for", name, "on", type, "scale."),
                 class = "BayesTools_informed_unavailable")
    }
    law <- if (effect) {
      prior("t", list(location = 0, scale = row[["scale"]], df = row[["df"]]))
    } else if (type == "rd") {
      prior("normal", list(mean = row[["shape"]], sd = row[["spread"]]), list(lower = 0))
    } else {
      prior("invgamma", list(shape = row[["shape"]], scale = row[["spread"]]))
    }
  }
  attr(law, "provenance") <- list(source = source, field = field, name = name,
                                   type = type, parameter = parameter, revision = "c076dc2c")
  law
}
