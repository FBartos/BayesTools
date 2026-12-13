# Versioned fitted-object schema contract.

.bt_parameter_encoding_version <- 1L
.bt_formula_name_map_version <- 1L
.bt_fit_contract_version <- 3L

.bt_fit_contract_components <- c(
  "name_encoding",
  "formula_name_map",
  "formula_design",
  "parameter_map",
  "draw_geometry"
)

#' JAGS formula name map and fitted-object contract
#'
#' @description
#' `JAGS_formula_name_map()` returns the persisted mapping between opaque JAGS
#' base names and semantic formula coordinates (kind, formula parameter, term
#' and role), with an injective encoded identifier of those fields. The
#' identifier does not replace the backend column name stored in a fit.
#' Downstream code should use this map or [parameter_coordinates()] rather
#' than parsing a JAGS name.
#'
#' `JAGS_fit_contract()` returns the schema contract attached to a fit.
#' `JAGS_validate_fit_contract()` checks the components named in `requires` and
#' requires unsupported objects to be refitted rather than adapted.
#' A saved fit must use the current parameter-map schema. An incompatible
#' map reports the saved and supported versions and requires refitting.
#'
#' Every error that asks to refit the model has class
#' `BayesTools_refit_required`: these validators, and every function that
#' reads fitted metadata, stop with it on a fit (or stored metadata or draw
#' geometry) created by another version of BayesTools, such as BayesTools
#' 0.3.0, or lacking fitted metadata the request requires. A fit whose
#' posterior samples lack coordinates the request needs because of its
#' monitoring or sampling settings (a quantity whose source coordinates were
#' not monitored in [parameter_draws()], random effects without
#' `random_monitor(latent = TRUE)` or `random_monitor(coefficients = TRUE)`
#' in [JAGS_evaluate_formula()] and [JAGS_bridgesampling()], or a
#' marginalized random-effect block) stops with the child class
#' `BayesTools_refit_monitoring` (also `BayesTools_refit_required`):
#' refitting with this version alone does not resolve it, and the message
#' names the settings to refit with. Callers match these classes, never the
#' message.
#'
#' @param fit fitted object created by [JAGS_fit()].
#' @param parameter optional formula parameter selecting one name map.
#' @param requires character vector naming required contract components.
#'
#' @return `JAGS_fit_contract_schema()` returns a data frame.
#' `JAGS_formula_name_map()` returns a `BayesTools_formula_name_map` data
#' frame (or a named list of them).
#' `JAGS_fit_contract()` returns a named list, and the validator returns it
#' invisibly.
#'
#' @export JAGS_formula_name_map
#' @export JAGS_fit_contract
#' @export JAGS_validate_fit_contract
#' @export JAGS_fit_contract_schema
#' @name JAGS_fit_contract
NULL

# Injective JAGS-safe identifier of structured formula-coordinate fields
# (named scalar character fields 'kind', 'formula_parameter', 'term' and
# 'role'), and its inverse.
.bt_parameter_encode <- function(fields){

  .bt_validate_parameter_encoding_fields(fields)
  encoded <- vapply(fields, .bt_utf8_hex_encode, character(1))
  paste0("BT1_", paste(encoded, collapse = "_"))
}

.bt_parameter_decode <- function(name){

  check_char(name, "name", check_length = 1L, allow_NA = FALSE)
  if(!grepl("^BT[0-9]+_", name)){
    stop("'name' is not a BayesTools encoded parameter name.", call. = FALSE)
  }
  version_text <- sub("^BT([0-9]+)_.*$", "\\1", name)
  version <- suppressWarnings(as.integer(version_text))
  if(!identical(version, .bt_parameter_encoding_version)){
    stop(
      "Encoded parameter name uses unsupported encoding version '",
      version_text, "'.",
      call. = FALSE
    )
  }
  match <- regexec(
    "^BT1_([0-9A-F]*)_([0-9A-F]*)_([0-9A-F]*)_([0-9A-F]*)$",
    name
  )
  parts <- regmatches(name, match)[[1L]]
  if(length(parts) != 5L){
    stop("Encoded parameter name is malformed.", call. = FALSE)
  }
  decoded <- vapply(parts[-1L], .bt_utf8_hex_decode, character(1))
  fields <- stats::setNames(
    as.list(unname(decoded)),
    c("kind", "formula_parameter", "term", "role")
  )
  .bt_validate_parameter_encoding_fields(fields)
  c(list(encoding_version = .bt_parameter_encoding_version), fields)
}

#' @rdname JAGS_fit_contract
JAGS_formula_name_map <- function(fit, parameter = NULL){

  check_char(parameter, "parameter", check_length = 1L, allow_NULL = TRUE,
             allow_NA = FALSE)
  JAGS_validate_fit_contract(
    fit,
    requires = c("name_encoding", "formula_name_map", "formula_design")
  )
  designs <- attr(fit, "formula_design", exact = TRUE)
  if(is.null(designs)){
    return(if(is.null(parameter)) list() else NULL)
  }
  maps <- lapply(designs, function(design){
    map <- design$name_map
    .bt_validate_formula_name_map(map)
    map
  })
  if(is.null(parameter)){
    return(maps)
  }
  if(!parameter %in% names(maps)){
    stop("Formula design for parameter '", parameter, "' was not found.",
         call. = FALSE)
  }
  maps[[parameter]]
}

#' @rdname JAGS_fit_contract
JAGS_fit_contract <- function(fit){

  if(!inherits(fit, "BayesTools_fit")){
    stop("'fit' must be a 'BayesTools_fit' object.", call. = FALSE)
  }
  if (inherits(fit, "bt_fit")) .bt_require_source(fit)
  contract <- attr(fit, "fit_contract", exact = TRUE)
  .bt_validate_fit_contract_object(contract)
  map <- attr(fit, "parameter_map", exact = TRUE)
  .bt_check_parameter_map_version(contract$parameter_map_version)
  if(is.list(map)) .bt_check_parameter_map_version(map[["schema_version"]])
  contract
}

#' @rdname JAGS_fit_contract
JAGS_validate_fit_contract <- function(fit, requires = character()){

  if(!identical(requires, character())){
    check_char(requires, "requires", check_length = FALSE, allow_NA = FALSE)
  }
  unknown <- setdiff(requires, .bt_fit_contract_components)
  if(length(unknown) > 0L){
    stop(
      "Unknown fitted-contract component",
      if(length(unknown) > 1L) "s: " else ": ",
      paste0("'", unknown, "'", collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  contract <- JAGS_fit_contract(fit)
  supported <- .bt_supported_fit_contract()
  for(component in requires){
    observed <- contract[[paste0(component, "_version")]]
    expected <- supported[[component]]
    if(length(observed) != 1L || is.na(observed) ||
       !identical(observed, expected)){
      .bt_stop_refit_required(
        "The fitted object has missing or unsupported '", component,
        "' metadata. Refit the model with this version of BayesTools."
      )
    }
  }
  invisible(contract)
}

#' @rdname JAGS_fit_contract
JAGS_fit_contract_schema <- function(){

  data.frame(
    field = c("schema_version", paste0(.bt_fit_contract_components, "_version")),
    type = rep("integer", length(.bt_fit_contract_components) + 1L),
    description = c(
      "Fitted-object contract schema version.",
      paste("Schema version for", gsub("_", " ", .bt_fit_contract_components), "metadata.")
    ),
    stringsAsFactors = FALSE
  )
}

.bt_validate_parameter_encoding_fields <- function(fields){

  if(!is.list(fields) || !identical(
    names(fields),
    c("kind", "formula_parameter", "term", "role")
  )){
    stop(
      "'fields' must be a named list containing, in order, 'kind', ",
      "'formula_parameter', 'term', and 'role'.",
      call. = FALSE
    )
  }
  valid <- vapply(fields, function(field){
    is.character(field) && length(field) == 1L && !is.na(field)
  }, logical(1))
  if(!all(valid)){
    stop("Every parameter-encoding field must be one non-missing character value.",
         call. = FALSE)
  }
  if(!nzchar(fields$kind) || !nzchar(fields$formula_parameter) ||
     !nzchar(fields$role)){
    stop("The 'kind', 'formula_parameter', and 'role' fields must not be empty.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.bt_utf8_hex_encode <- function(x){

  bytes <- as.integer(charToRaw(enc2utf8(x)))
  paste(sprintf("%02X", bytes), collapse = "")
}

.bt_utf8_hex_decode <- function(x){

  if(nchar(x) %% 2L != 0L){
    stop("Encoded parameter name contains malformed UTF-8 bytes.", call. = FALSE)
  }
  if(!nzchar(x)){
    return("")
  }
  starts <- seq.int(1L, nchar(x), by = 2L)
  values <- strtoi(substring(x, starts, starts + 1L), base = 16L)
  if(anyNA(values)){
    stop("Encoded parameter name contains malformed hexadecimal bytes.",
         call. = FALSE)
  }
  out <- rawToChar(as.raw(values))
  Encoding(out) <- "UTF-8"
  if(!validUTF8(out)){
    stop("Encoded parameter name contains invalid UTF-8.", call. = FALSE)
  }
  out
}

.bt_formula_name_map_empty <- function(){

  out <- data.frame(
    encoded_name = character(),
    jags_name = character(),
    kind = character(),
    formula_parameter = character(),
    term = character(),
    role = character(),
    stringsAsFactors = FALSE
  )
  class(out) <- c("BayesTools_formula_name_map", "data.frame")
  attr(out, "schema_version") <- .bt_formula_name_map_version
  out
}

.bt_formula_name_map <- function(jags_name, kind, formula_parameter, term, role){

  fields <- Map(function(kind_i, parameter_i, term_i, role_i){
    list(
      kind = kind_i,
      formula_parameter = parameter_i,
      term = term_i,
      role = role_i
    )
  }, kind, formula_parameter, term, role)
  encoded_name <- vapply(fields, .bt_parameter_encode, character(1))
  out <- data.frame(
    encoded_name = encoded_name,
    jags_name = jags_name,
    kind = kind,
    formula_parameter = formula_parameter,
    term = term,
    role = role,
    stringsAsFactors = FALSE
  )
  class(out) <- c("BayesTools_formula_name_map", "data.frame")
  attr(out, "schema_version") <- .bt_formula_name_map_version
  .bt_validate_formula_name_map(out)
  out
}

.bt_validate_formula_name_map <- function(map){

  required <- c(
    "encoded_name", "jags_name", "kind", "formula_parameter", "term", "role"
  )
  valid <- inherits(map, "BayesTools_formula_name_map") &&
    is.data.frame(map) &&
    identical(attr(map, "schema_version", exact = TRUE),
              .bt_formula_name_map_version) &&
    all(required %in% names(map))
  if(!valid){
    .bt_stop_refit_required(
      "Formula name-map metadata are missing or unsupported. Refit the model with this version of BayesTools."
    )
  }
  if(anyNA(map[, required, drop = FALSE]) ||
     any(!nzchar(map$encoded_name)) || any(!nzchar(map$jags_name)) ||
     anyDuplicated(map$encoded_name) || anyDuplicated(map$jags_name)){
    .bt_stop_refit_required("Formula name-map metadata contain missing or duplicate names. Refit the model with this version of BayesTools.")
  }
  if(nrow(map) > 0L){
    for(i in seq_len(nrow(map))){
      # a malformed JAGS name or an encoded name of another encoding version is
      # stale metadata of the fit: refit, not a plain error
      decoded <- tryCatch({
        .bt_check_jags_node_name(map$jags_name[i], "name_map$jags_name")
        .bt_parameter_decode(map$encoded_name[i])
      }, error = function(e){
        .bt_stop_refit_required(
          "Formula name-map metadata contain an invalid name (",
          conditionMessage(e), "). Refit the model with this version of BayesTools."
        )
      })
      expected <- as.list(map[i, c("kind", "formula_parameter", "term", "role")])
      if(!identical(unname(decoded[names(expected)]), unname(expected))){
        .bt_stop_refit_required("Formula name-map encoded and semantic fields disagree. Refit the model with this version of BayesTools.")
      }
    }
  }
  invisible(TRUE)
}

# The error of every message that asks to refit the model (a fit or its stored
# metadata that need refitting, not supplied inputs that differ from the fitted
# ones, .bt_stop_formula_input_mismatch()): class
# BayesTools_refit_required, preceded by the child classes in 'class' (e.g.
# BayesTools_refit_monitoring, for posterior samples that lack coordinates the
# request needs because of the fit's monitoring or sampling settings). The
# message is built from '...' as stop() builds it; 'fields' are further named
# fields of the condition (e.g. the 'blocks' of a random-effect refusal).
# Callers match the classes, never the message; a source test checks that no
# other call raises a refit message.
.bt_stop_refit_required <- function(..., class = NULL, fields = list()){

  message <- paste(unlist(lapply(list(...), as.character)), collapse = "")
  stop(structure(
    c(list(message = message, call = NULL), fields),
    class = c(class, "BayesTools_refit_required", "error", "condition")
  ))
}

# Fits without the parameter map and fit contract of this version (such as
# fits created by BayesTools 0.3.0) must be refitted: every function that
# reads fitted metadata refuses them with the "Refit ..." message of the
# summary tables (class BayesTools_refit_required). Returns the fitted
# coordinate table.
.bt_require_fit_contract <- function(fit, argument = "fit"){

  if(!inherits(fit, "BayesTools_fit")){
    .bt_stop_refit_required(
      "'", argument, "' must be a 'BayesTools_fit' created by JAGS_fit(). ",
      "Refit the model with this version of BayesTools."
    )
  }
  coordinates <- parameter_coordinates(fit)
  JAGS_validate_fit_contract(fit, requires = .bt_fit_contract_components)

  coordinates
}

.bt_supported_fit_contract <- function(){

  list(
    name_encoding = .bt_parameter_encoding_version,
    formula_name_map = .bt_formula_name_map_version,
    formula_design = .bt_formula_design_schema_version(),
    parameter_map = .bt_parameter_map_version,
    draw_geometry = .bt_draw_geometry_version
  )
}

.bt_attach_fit_contract <- function(fit){

  if(inherits(fit, "error")){
    return(fit)
  }
  supported <- .bt_supported_fit_contract()
  attr(fit, "fit_contract") <- c(
    list(schema_version = .bt_fit_contract_version),
    stats::setNames(supported, paste0(names(supported), "_version"))
  )
  fit
}

.bt_validate_fit_contract_object <- function(contract){

  required <- JAGS_fit_contract_schema()$field
  valid <- is.list(contract) && identical(names(contract), required) &&
    identical(contract$schema_version, .bt_fit_contract_version)
  if(!valid){
    .bt_stop_refit_required(
      "The fitted object does not contain a supported schema contract. Refit the model with this version of BayesTools."
    )
  }
  values <- contract[required]
  scalar_integer <- vapply(values, function(value){
    is.integer(value) && length(value) == 1L
  }, logical(1))
  if(!all(scalar_integer)){
    .bt_stop_refit_required(
      "The fitted-object schema contract is malformed. Refit the model with this version of BayesTools."
    )
  }
  invisible(TRUE)
}
