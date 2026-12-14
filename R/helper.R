check_mixture <- function(key, data) {
  if(stringr::str_detect(key, "mixture", negate = TRUE)) return(data)

  # CHECK: genotype col available
  if (!"genotype" %in% names(data))
    stop("The mixture approach needs a column 'genotype' (with values 'HAB', 'MAB' and/or 'LAB').",
         call. = FALSE)

  # CHECK: no NA's in genotype col
  if (anyNA(data$genotype))
    stop("Column 'genotype' contains missing values (NA). Every row needs HAB, MAB or LAB.",
         call. = FALSE)

  # wrong string for gentotype vals
  bad <- dplyr::setdiff(unique(as.character(data$genotype)), c("HAB", "MAB", "LAB"))
  if (length(bad))
    stop("Unexpected genotype value(s): ", paste(bad, collapse = ", "),
         ". Expected HAB, MAB or LAB.", call. = FALSE)

  data |>
    dplyr::mutate(prophigh = dplyr::case_when(genotype == "HAB" ~ 1,
                                              genotype == "MAB" ~ 0.5,
                                              genotype == "LAB" ~ 0),
                  proplow  = 1 - prophigh)
}

stan_dir <- function(folder = c("stan_models", "stan_convolutions")) {
  folder <- match.arg(folder)
  dir <- system.file(folder, package = "simbakit")
  if (!nzchar(dir))
    stop("Stan folder '", folder, "' not found. Is the 'simbakit' package installed correctly?",
         call. = FALSE)
  invisible(dir)
}

check_existence <- function(object, folder = c("stan_models", "stan_convolutions"), prefix) {
  folder <- match.arg(folder)
  dir    <- stan_dir(folder)

  if (!file.exists(file.path(dir, paste0(prefix, object, ".stan")))) {
    avail <- list.files(dir, pattern = paste0("^", prefix, ".*\\.stan$")) |>
      stringr::str_remove(paste0("^", prefix)) |>
      stringr::str_remove("\\.stan$")

    pattern <- if (folder == "stan_convolutions") "[TC]" else "[TC]_[irr_origin]_[bp]_[mixture]"

    stop("'", object, "' is not implemented.\n",
         "  Available options (pattern ", pattern, "): ", paste(avail, collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(object)
}

stan_params <- function(key) {
  path <- file.path(stan_dir("stan_models"), paste0("log_stan_", key, ".stan"))

  code <- readLines(path, warn = FALSE) |>
    stringr::str_remove("//.*$") |>                         # drop comments
    paste(collapse = " ")

  args <- code |>
    stringr::str_replace(paste0(".*log_stan_", key, "\\s*\\(([^)]*)\\).*"), "\\1") |>
    stringr::str_split_1(",") |>
    stringr::str_trim() |>
    stringr::str_remove("^real\\s+")

  # covariates start at prophigh (mixture) or time (fixed), whichever comes first
  t_pos <- purrr::detect_index(args, \(a) a %in% c("prophigh", "time"))
  if (t_pos == 0)
    stop("Neither `prophigh` nor `time` found in the signature of log_stan_", key, call. = FALSE)

  covs <- args[t_pos:length(args)] |>
    dplyr::case_match("time" ~ "frame_mid",
                      "bloodval" ~ "meanblood",
                      .default = args[t_pos:length(args)])

  list(model_params = args[seq_len(t_pos - 1)], covs = covs)
}
