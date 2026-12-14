#' Prior Template
#'
#' Function to generate a template for the priors of a SiMBA model formula created with [simba_model()].
#' The priors are pre-filled with defaults: replace the placeholders (`[ESTIMATE]` and `[SD]`)
#' and adapt defaults using domain knowledge specific to your radiotracer.
#'
#' @param model Brms formula object printed by [simba_model()], e.g. `simba_fit_formula_2TC_BPp`.
#' @param data Data frame including TAC data with all covariates used in `model`. For the mixture approach:
#' column `genotype` (with values `"HAB"`, `"MAB"` and/or `"LAB"`) is required.
#' @param family Response distribution. Default is `gaussian()`.
#'
#' @returns A template for the priors of a SiMBA model formula created with [simba_model()].
#' Copy the printed template into your script, adapt and run it.
#' @export
#'
#' @examples
#' \dontrun{
#' simba_model("2TC")
#' # copy the printed formula into your script, adapt and run it. Then:
#' simba_priors(simba_fit_formula_2TC_BPp, data = my_data)
#' }
simba_priors <- function(model, data, family = stats::gaussian()) {

  model_name <- deparse(substitute(model))
  key <- sub(pattern = "simba_fit_formula_", replacement = "", x = model_name)

  # CHECK and PREP iff approach=="mixture"
  data <- check_mixture(key = key, data = data)

  gp <- dplyr::as_tibble(brms::get_prior(model, data = data,
                                         family = family))

  # list all covariates
  covariates <- model$pforms |>
    purrr::map(all.vars) |>
    purrr::list_c() |>
    unique()

  # find the pattern in all covariates, e.g. regionAmygdala, regionACC -> region
  # covariates <- covariates[order(nchar(covariates), decreasing = TRUE)]
  pattern <- paste0("^(", paste(covariates, collapse = "|"), ")")

  # sort priors
  gp <- gp |>
    dplyr::mutate(
      block = dplyr::case_when(
        class == "b" & coef == ""                                                    ~ 1,   # drop
        dpar == "sigma" & class == "sd" & coef != "Intercept"                        ~ 9,   # drop
        class == "sd" & (!coef %in% c("Intercept", "")) & group != "" & nlpar != ""  ~ 5,
        (class == "sd"  & group == "" ) | (class == "sds"  & coef == "" )            ~ 6,   # drop
        dpar == "sigma"                                                              ~ 8,
        class == "b"  & coef == "Intercept"                                          ~ 2,   # population-level
        class == "b"                                                                 ~ 3,
        class == "sd" & coef == "Intercept"                                          ~ 4,
        class == "sd"                                                                ~ 7,   # drop
        class == "cor" &  group == ""                                                ~ 10,  # drop
        class == "cor"                                                               ~ 11,
        .default                                                                     = 12
      )
    ) |>
    # drop the parent priors: we overwrite them anyway since we specifying each child prior
    dplyr::filter(!block %in% c(1, 6, 7, 9, 10))

  # longest covariate name that matches for all
  gp <- gp |>
    dplyr::mutate(covariate = dplyr::coalesce(stringr::str_extract(coef, pattern), coef))

  # sort sigma block
  gp <- gp |>
    dplyr::mutate(
      sub = dplyr::case_when(
        dpar != "sigma"                              ~ 0,
        class == "b"   & coef == ""                  ~ 1,  # default for sigma
        class == "b"   & coef == "Intercept"         ~ 2,  # intercept
        class == "b"   & coef == "sframe_mid_1"      ~ 4,  # smooth, fixed part
        class == "b"                                 ~ 3,  # covariate effects
        class == "sds"                               ~ 5,  # smooth SDs
        class == "sd"  & group == ""                 ~ 6,  # default SD
        class == "sd"  & coef == ""                  ~ 7,  # SD per grouping factor
        class == "sd"                                ~ 8,  # SD of intercept per group
        .default                                     = 9
      )
    ) |>
    dplyr::arrange(block, sub, covariate, group, dpar, nlpar, class, coef)

  # set block names
  block_names <- c("drop",
                   "population-level effect: default per parameter",
                   "fixed effect",
                   "random effect",
                   "random slopes",
                   "drop",
                   "drop",
                   "sigma (log-space)",
                   "drop",
                   "drop",
                   "correlation",
                   "other")

  # set section headers, iff block is divided
  gp <- gp |>
    dplyr::mutate(
      section = dplyr::case_when(
        block == 3 ~ paste0(block_names[3], ", covariate: ", covariate),
        block == 4 ~ paste0(block_names[4], ", grouping factor: ", group),
        block == 5 ~ paste0(block_names[5], ", covariate: ", covariate, ", grouping factor: ", group),
        .default   = block_names[block]
      )
    )

  # set default priors
  gp <- gp |>
    dplyr::mutate(
      c_prior = dplyr::case_when(
        prior != ""                                             ~ prior,
        class == "cor" & group == "sub"                         ~ "lkj(1)",
        class == "cor"                                          ~ "lkj(2)",
        coef == "sframe_mid_1"                                  ~ "student_t(3, 0, 4)",
        dpar == "sigma" & coef == "Intercept" & class != "sd"   ~ "normal(-1, 0.2)",
        coef %in% c("logRegSize_c", "logdur_c")                 ~ "normal(0, 0.3)",
        coef == "logInjRad_c"                                   ~ "normal(0, 0.5)",
        class == "sd" & dpar == "sigma" & group == "pet"        ~ "normal(0, 0.3)",
        class == "sd" & dpar == "sigma" & group == "region"     ~ "normal(0, 0.1)",
        class == "sd"                                           ~ "normal(0,[SD])",
        class == "sds"                                          ~ "student_t(3, 0, 2.5)",
        dpar == "sigma"                                         ~ "normal(0,[SD])",
        coef == "Age_dec_c"                                     ~ "normal(0,0.1)",
        stringr::str_detect(coef, "exM")                        ~ "normal(0, 0.05)",
        stringr::str_detect(coef, "region")                     ~ "normal(0, 0.3)",
        coef != "Intercept"                                     ~ "normal(0,[SD])",
        .default                                                = "normal([ESTIMATE],[SD])"
      ),
      c_prior = paste0('"', c_prior, '"')
    )

  # each argument gets a leading ','
  arg <- function(nm, x) dplyr::if_else(x == "", "", paste0(", ", nm, ' = "', x, '"'))

  # pad a column to widest entry
  pad <- function(x) stringr::str_pad(x, width = max(stringr::str_length(x)), side = "right")

  # adapt prior block
  gp <- gp |>
    dplyr::mutate(
      c_class = dplyr::if_else(class == "b", "", arg("class", class)),
      c_coef  = arg("coef", coef),
      c_group = arg("group", group),
      c_par   = dplyr::if_else(nlpar != "", arg("nlpar", nlpar), arg("dpar", dpar)),
      dplyr::across(c_prior:c_par, pad),
      line    = paste0("set_prior(",
                       stringr::str_trim(paste0(c_prior, c_class, c_coef, c_group, c_par), side = "right"),
                       ")"),
      line    = paste0("  ", line, dplyr::if_else(dplyr::row_number() < dplyr::n(), ",", ""))
    )

  out <- purrr::map(unique(gp$section),
                    \(s) c(paste0("  # ", s), gp$line[gp$section == s], ""))

  note <- paste0(
    "# NOTE: Specify priors using domain knowledge specific to your radiotracer.\n",
    "#       See Matheson & Ogden (2019), NeuroImage, for general guidance on prior choice.\n\n"
  )

  cat(note, "prior_", key, " <- c(\n",
      paste(purrr::list_c(out), collapse = "\n"),
      ")\n", sep = "")
  invisible(gp)
}
