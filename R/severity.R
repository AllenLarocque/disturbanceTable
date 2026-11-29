#' Step a severity to a grid
#'
#' Severity is stored continuous in `[0, 1]`. Rounding to a grid happens only
#' in the apply step, through `severityStep`. For example, CBM runs use
#' `severityStep = 0.05`; `NA` (the default) keeps the exact value.
#'
#' @param severity Numeric vector of severities in `[0, 1]`. `NA` values stay `NA`.
#' @param severityStep `NA` for no stepping, or a single number in `(0, 1]`.
#'   Each severity becomes `round(severity / severityStep) * severityStep`,
#'   clamped to `[0, 1]`.
#' @return A numeric vector the same length as `severity`. If `severityStep`
#'   is `NA`, `severity` is returned unchanged.
#' @examples
#' stepSeverity(c(0.37, 0.92), 0.05)
#' stepSeverity(c(0.37, 0.92))
#' @export
stepSeverity <- function(severity, severityStep = NA) {
  noStep <- is.atomic(severityStep) && is.null(dim(severityStep)) &&
    length(severityStep) == 1L && is.na(severityStep) && !is.nan(severityStep)
  if (noStep) return(severity)
  if (!is.numeric(severityStep) || length(severityStep) != 1L ||
      is.na(severityStep) || severityStep <= 0 || severityStep > 1)
    stop("severityStep must be NA or a single number in (0, 1]", call. = FALSE)
  pmin(pmax(round(severity / severityStep) * severityStep, 0), 1)
}

#' Combine severities applied to the same area
#'
#' Combines independent severities acting on the same cohort or area.
#' The fraction remaining is `prod(1 - severity)`, the product of the
#' fractions remaining; the combined severity is its complement,
#' `1 - prod(1 - severity)`.
#'
#' @param severity Numeric vector of severities in `[0, 1]`.
#' @return A numeric scalar. `numeric(0)` gives `0` (nothing applied).
#' @examples
#' combineSeverity(c(0.3, 0.3))
#' @export
combineSeverity <- function(severity) {
  1 - prod(1 - severity)
}
