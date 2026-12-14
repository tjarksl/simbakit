#' Model Formula Template
#'
#' Function to generate a template for the brms SiMBA model formula specifications.
#' The model is pre-filled with default fixed and random effects: adapt defaults
#' using domain knowledge specific to your radiotracer.
#'
#' @param TC String specifying the tissue compartment model. Options are the
#' reversible models `"1TC"`,  `"2TC"` and `"3TC"`, as well as the irreversible models `"2TC3k"` and `"3TC5k"`.
#' We will also implement reference tissue models in the future.
#' @param bp Estimating either `"BPp"` (default) or `"BPnd"`. Second is only valid for reversible models
#' since `"BPnd"` tends to be unstable for irreversible TC models. Is ignored for the 1TC model.
#' @param irr_origin Specifying the origin of the irreversible rate constant for irreversible models.
#' Options are plasma `"P"` and nondisplaceable compartment `"ND"` for the 2TC3k model,
#' while  plasma `"P"`, nondisplaceable compartment `"ND"` and specific compartment `"S"` for the 3TC5k model.
#' May not be filled for reversible TC models.
#' @param multivariate Logical. If `FALSE` (the default), model is estimated in a univariate way, e.g. setting the covariance matrix to zero.
#' `"TRUE"` adds a multivariate structure on sub, pet, region and tac (pet:region) level.
#' @param covariates Optional. Add fixed-effect covariates here to avoid having to specify it by hand later in the model itself.
#' @param mixture Logical, applicable only for data affected by the rs6971 polymorphism (e.g. marker TSPO).
#' If `TRUE`, the mixed-affinity binders are calculated as an equal-weighted mixture of high- and low-affinity binders instead of as a fixed effects.
#' Requires a genotype column (HAB, MAB, LAB) in the data.
#'
#' @returns A template for the brms formula of a SiMBA model formula.
#' Copy the printed template into your script, adapt and run it.
#' @export
#'
#' @author Lisa M Tjarks, \email{lisamia.tjarks@@gmail.com}
#'
#' @seealso \code{\link{simba_priors}}, \code{\link{simba_prep}},
#' \code{\link{simba_predict}}
#'
#' @examples
#' simba_model("2TC")
#' simba_model("2TC", bp = "BPnd")
#' simba_model("3TC5k", irr_origin = "ND", mixture = TRUE)
simba_model <- function(TC,
                        bp = c("BPp", "BPnd"),
                        irr_origin  = NULL,
                        multivariate = FALSE,
                        covariates = NULL,
                        mixture = FALSE
) {

  # CHECK: early check to kick out wrong TC specifications
  if (!is.character(TC) || length(TC) != 1)
    stop("`TC` must be a single character string, e.g. \"3TC5k\".", call. = FALSE)

  bp <- match.arg(bp)

  # CHECK: Is the convolution for the tissue-compartment model (TC) implemented?
  check_existence(object = TC, folder = "stan_convolutions", prefix = "conv_fengconv_")

  approach <- if (mixture) "mixture"

  # KEY for model specification, e.g. "3TC5k_ND_BPp" or "3TC5k_ND_BPp_mixture" or "2TC_BPp" or "1TC"
  key <- paste(c(TC, irr_origin, bp[TC != "1TC"], approach), collapse = "_")

  # CHECK: Does KEY exist in stan models?
  check_existence(object = key, folder = "stan_models", prefix = "log_stan_")

  # model and covariate params (extracted from stan model)
  params       <- stan_params(key)
  model_params <- params$model_params
  fun_args   <- c(model_params, params$covs)

  sigma <- c("s(frame_mid)", "logRegSize_c", "logInjRad_c", "logdur_c", "(1 | region)", "(1 | pet)")
  random <- if (multivariate) {
    c("(1 | s | sub)", "(1 | r | region)", "(1 | p | pet)", "(1 | t | pet:region)")
  } else {
    c("(1 | sub)", "(1 | region)", "(1 | pet)", "(1 | pet:region)")
  }

  # default full right-hand sides
  full_rhs <- paste(c("1", covariates, random), collapse = " + ")

  # write the whole function block
  lines <- dplyr::tibble(lhs = c("TAC", "brms::lf(sigma", model_params)) |>
    dplyr::mutate(
      rhs = dplyr::case_when(
        lhs == "TAC"                   ~ paste0("log_stan_", key, "(", paste(fun_args, collapse = ", "), ")"),
        lhs == "lf(sigma"              ~ paste0(paste(c("1", sigma), collapse = " + "), ", center = FALSE)"),
        stringr::str_ends(lhs, "diff") ~ "1",
        lhs == "logvB"                 ~ "1 + (1 | sub) + (1 | region) + (1 | pet)",
        .default                       = full_rhs
      ),
      line = paste0(stringr::str_pad(lhs, max(stringr::str_length(lhs)), "right"), " ~ ", rhs)
    ) |>
    dplyr::pull(line)

  note <- paste0(
    "# NOTE: Adapt the model formula using domain knowledge specific to your radiotracer.\n",
    "#       Do not change the object name, the left-hand sides (TAC, logK1, ...) and the first formula (TAC ~ log_stan_<key>(...)).\n\n"
  )

  cat(note, "simba_fit_formula_", key, " <- brms::bf(\n",
      paste0("  ", lines, ",\n", collapse = ""),
      "  nl = TRUE, center = TRUE\n)\n", sep = "")

  invisible(lines)
}
