# cleans the raw field sheet, derives month labels / log-transforms / Fulton's K
source("scripts/helpers.R")
library(dplyr)
library(readr)

raw <- read_csv("data/Ev_population_data.csv", show_col_types = FALSE)

required_columns <- c("ID", "Month", "Year", "Serial_Number", "Site", "Sex", "BW_g", "CW_mm", "Sample_Date")
missing_columns <- setdiff(required_columns, names(raw))
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

month_lookup <- setNames(seq_along(month.name), month.name)
site_levels <- c("Gewakhali", "Hiron Point", "Pashakhali")

crabs <- raw |>
  transmute(
    ID = as.integer(ID),
    Month = trimws(Month),
    Year = as.integer(Year),
    Serial_Number = as.integer(Serial_Number),
    Site = factor(trimws(Site), levels = site_levels),
    Sex = factor(trimws(Sex), levels = c("M", "F")),
    BW_g = as.numeric(BW_g),
    CW_mm = as.numeric(CW_mm),
    Sample_Date = as.Date(Sample_Date)
  ) |>
  mutate(
    Month_Number = month_lookup[Month],
    Month_Label = sprintf("%s-%02d", month.abb[Month_Number], Year %% 100),
    Sex_Label = factor(ifelse(Sex == "M", "Male", "Female"), levels = c("Male", "Female")),
    log10_CW = log10(CW_mm),
    log10_BW = log10(BW_g),
    Fulton_K = 100 * BW_g / CW_mm^3
  ) |>
  arrange(Sample_Date, Site, Sex, ID)

if (anyNA(crabs[c("Site", "Sex", "Sex_Label", "CW_mm", "BW_g", "Sample_Date")])) {
  stop("Some records have missing Site, Sex, CW_mm, BW_g or Sample_Date after cleaning.")
}
if (any(crabs$CW_mm <= 0 | crabs$BW_g <= 0)) {
  stop("CW_mm and BW_g must be positive.")
}

write_csv(crabs, "data/analysis_data.csv")

cat(nrow(crabs), "records retained,", sum(crabs$Sex == "M"), "males,", sum(crabs$Sex == "F"), "females\n")
cat("CW range:", range_text(crabs$CW_mm), "mm\n")
