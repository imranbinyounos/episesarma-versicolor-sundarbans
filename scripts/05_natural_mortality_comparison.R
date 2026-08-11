# Hoenig (1983) M vs four alternative estimators (FSA::metaM) -> Table S6
# Pauly's (1980) temperature-growth M ends up above Z here, kept only as a
# diagnostic (see Discussion).
source("scripts/helpers.R")
library(dplyr)
library(FSA)

growth <- read.csv("results/tables/supporting/growth_parameters_full.csv", stringsAsFactors = FALSE)

# method code -> (display label, role in the paper)
reported_methods <- tribble(
  ~Method, ~Model, ~Comment,
  "HoenigO", "Hoenig (1983) longevity regression", "Primary estimator",
  "HewittHoenig", "Hewitt and Hoenig (2005)", "Sensitivity estimate",
  "tmax1", "Then et al. (2015), tmax model", "Sensitivity estimate",
  "JensenK1", "Jensen (1996) K-based model", "Sensitivity estimate",
  "PaulyL", "Pauly (1980), temperature-growth diagnostic", "Diagnostic estimate"
)

compare_models <- function(sex_label) {
  row <- filter(growth, Sex == sex_label)
  estimates <- metaM(
    reported_methods$Method,
    tmax = row$Tmax_years, K = row$K_per_year, Linf = row$Linf_mm / 10, Temp = 28,
    verbose = FALSE
  )

  reported_methods |>
    left_join(select(estimates, Method = method, M = M), by = "Method") |>
    mutate(
      Sex = sex_label,
      F_per_year = row$Z_per_year - M,
      E = F_per_year / row$Z_per_year
    ) |>
    mutate(
      F_per_year = ifelse(F_per_year < 0, NA, F_per_year),
      E = ifelse(is.na(F_per_year), NA, E)
    ) |>
    select(Sex, Model, M_per_year = M, F_per_year, E, Comment)
}

table_s6 <- bind_rows(lapply(c("Male", "Female", "Combined"), compare_models)) |>
  round_numeric(3)

write.csv(table_s6, "results/tables/Table_S6.csv", row.names = FALSE, na = "-")
print(table_s6)
