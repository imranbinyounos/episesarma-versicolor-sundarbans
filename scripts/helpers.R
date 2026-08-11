# functions shared across the analysis scripts
# run everything with the repo root as working directory

p_value_text <- function(p) {
  ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

mean_sd_text <- function(x, digits = 2) {
  sprintf(paste0("%.", digits, "f +/- %.", digits, "f"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

range_text <- function(x, digits = 2) {
  sprintf(paste0("%.", digits, "f-%.", digits, "f"), min(x, na.rm = TRUE), max(x, na.rm = TRUE))
}

# 95% percentile bootstrap interval, formatted as "low-high".
ci_text <- function(x, digits = 3) {
  q <- quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  sprintf(paste0("%.", digits, "f-%.", digits, "f"), q[1], q[2])
}

round_numeric <- function(data, digits = 3) {
  dplyr::mutate(data, dplyr::across(where(is.numeric), ~ round(.x, digits)))
}

# Hoenig's (1983) longevity-based natural mortality estimator.
hoenig_m <- function(tmax) exp(1.44 - 0.982 * log(tmax))

# Pauly's (1980) temperature-growth natural mortality estimator (sensitivity check only).
pauly_m <- function(linf_cm, k, temperature = 28) {
  10 ^ (-0.0066 - 0.279 * log10(linf_cm) + 0.6543 * log10(k) + 0.4634 * log10(temperature))
}

growth_performance <- function(linf_mm, k) log10(k) + 2 * log10(linf_mm)

# Builds a monthly length-frequency object from individual CW measurements,
# dropping any empty length classes at the tails.
build_lfq <- function(data, bin_size_cm = 0.2) {
  lfq <- TropFishR::lfqCreate(
    data,
    Lname = "CW_mm",
    Dname = "Sample_Date",
    bin_size = bin_size_cm,
    length_unit = "mm",
    aggregate_dates = TRUE,
    plot = FALSE
  )
  keep <- rowSums(lfq$catch) > 0
  lfq$catch <- lfq$catch[keep, , drop = FALSE]
  lfq$midLengths <- lfq$midLengths[keep]
  lfq
}

read_crab_data <- function(with_condition = FALSE) {
  file <- if (with_condition) "data/analysis_data_with_condition.csv" else "data/analysis_data.csv"
  if (!file.exists(file)) stop("Run scripts/01_prepare_data.R first (", file, " not found).")
  read.csv(file, stringsAsFactors = FALSE) |>
    dplyr::mutate(
      Sample_Date = as.Date(Sample_Date),
      Sex = factor(Sex, levels = c("M", "F")),
      Sex_Label = factor(Sex_Label, levels = c("Male", "Female"))
    )
}

subset_by_sex <- function(data, sex_code) {
  if (is.null(sex_code) || sex_code == "Combined") return(data)
  dplyr::filter(data, Sex == sex_code)
}
