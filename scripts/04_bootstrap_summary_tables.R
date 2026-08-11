# bootstrap median Linf/K -> refit Z, M, F, E, L50, L75 on the original
# (non-resampled) LFQ, CIs from the replicate distribution -> Table 3, Table 4
source("scripts/helpers.R")
library(dplyr)
library(TropFishR)

crabs <- read_crab_data(with_condition = TRUE)
bootstraps <- read.csv("results/tables/supporting/elefan_bootstrap_replicates.csv", stringsAsFactors = FALSE) |>
  filter(Success)
growth_full <- read.csv("results/tables/supporting/growth_parameters_full.csv", stringsAsFactors = FALSE)

bin_size_cm <- 0.2

medians <- bootstraps |>
  group_by(Sex) |>
  summarise(Linf_mm = median(Linf_mm), K_per_year = median(K_per_year), .groups = "drop")

recompute_from_median <- function(sex_label) {
  sex_code <- if (sex_label == "Combined") "Combined" else substr(sex_label, 1, 1)
  data <- subset_by_sex(crabs, sex_code)
  linf_mm <- medians$Linf_mm[medians$Sex == sex_label]
  k <- medians$K_per_year[medians$Sex == sex_label]

  lfq <- build_lfq(data, bin_size_cm)
  lfq$par <- list(Linf = linf_mm / 10, K = k, t0 = 0, C = 0, ts = 0)
  lfq$Linf <- linf_mm / 10
  lfq$K <- k
  lfq$t0 <- 0

  catch_curve <- catchCurve(lfq, catch_columns = seq_len(ncol(lfq$catch)), calc_ogive = TRUE, auto = TRUE, plot = FALSE)
  tmax <- 3 / k
  m_hoenig <- hoenig_m(tmax)
  f <- catch_curve$Z - m_hoenig

  list(
    point = tibble(
      Sex = sex_label, Linf_mm = linf_mm, K_per_year = k,
      Phi_prime = growth_performance(linf_mm, k),
      Z_per_year = catch_curve$Z, M_Hoenig_per_year = m_hoenig,
      M_Pauly_28C_per_year = pauly_m(linf_mm / 10, k),
      F_per_year = f, E = f / catch_curve$Z,
      L50_mm = catch_curve$L50 * 10, L75_mm = catch_curve$L75 * 10, Tmax_years = tmax
    ),
    catch_points = tibble(
      Sex = sex_label, CW_mid_mm = catch_curve$midLengths * 10, Relative_age = catch_curve$t_midL,
      lnC_dt = catch_curve$lnC_dt,
      Selected = seq_along(catch_curve$t_midL) >= catch_curve$reg_int[1] & seq_along(catch_curve$t_midL) <= catch_curve$reg_int[2],
      Z = catch_curve$Z
    )
  )
}

recomputed <- lapply(medians$Sex, recompute_from_median)
names(recomputed) <- medians$Sex

point_estimates <- bind_rows(lapply(recomputed, `[[`, "point"))
catch_curve_points <- bind_rows(lapply(recomputed, `[[`, "catch_points")) |> round_numeric(4)

bootstrap_intervals <- bootstraps |>
  group_by(Sex) |>
  summarise(
    Growth_bootstraps = n(),
    Linf_CI_mm = ci_text(Linf_mm), K_CI_per_year = ci_text(K_per_year), Phi_prime_CI = ci_text(Phi_prime),
    Z_CI_per_year = ci_text(Z_per_year), M_CI_per_year = ci_text(M_Hoenig_per_year),
    F_CI_per_year = ci_text(F_per_year), E_CI = ci_text(E),
    L50_CI_mm = ci_text(L50_mm), L75_CI_mm = ci_text(L75_mm),
    .groups = "drop"
  )

growth_parameters_full <- growth_full |>
  dplyr::select(-any_of(c("Linf_mm", "K_per_year", "Phi_prime", "Z_per_year", "M_Hoenig_per_year",
                    "M_Pauly_28C_per_year", "F_per_year", "E", "L50_mm", "L75_mm", "Tmax_years"))) |>
  left_join(point_estimates, by = "Sex") |>
  left_join(bootstrap_intervals, by = "Sex") |>
  round_numeric(3)
write.csv(growth_parameters_full, "results/tables/supporting/growth_parameters_full.csv", row.names = FALSE, na = "")
write.csv(catch_curve_points, "results/tables/supporting/catch_curve_points.csv", row.names = FALSE, na = "")

# Table 3
with_ci <- function(estimate, ci, digits) sprintf(paste0("%.", digits, "f (%s)"), estimate, ci)

group_order <- c("Male", "Female", "Combined")
g <- growth_parameters_full[match(group_order, growth_parameters_full$Sex), ]

table_3 <- tibble(
  Parameter = c("Asymptotic carapace width, CW∞ (mm)", "Growth coefficient, K (yr-1)", "Growth performance index, Φ′"),
  Male = c(with_ci(g$Linf_mm[1], g$Linf_CI_mm[1], 2), with_ci(g$K_per_year[1], g$K_CI_per_year[1], 3), with_ci(g$Phi_prime[1], g$Phi_prime_CI[1], 3)),
  Female = c(with_ci(g$Linf_mm[2], g$Linf_CI_mm[2], 2), with_ci(g$K_per_year[2], g$K_CI_per_year[2], 3), with_ci(g$Phi_prime[2], g$Phi_prime_CI[2], 3)),
  Combined = c(with_ci(g$Linf_mm[3], g$Linf_CI_mm[3], 2), with_ci(g$K_per_year[3], g$K_CI_per_year[3], 3), with_ci(g$Phi_prime[3], g$Phi_prime_CI[3], 3))
)

# Table 4
table_4 <- tibble(
  Parameter = c(
    "Total mortality, Z (yr-1)", "Natural mortality, M (yr-1)", "Fishing mortality, F (yr-1)",
    "Exploitation rate, E", "Carapace width at 50% capture, L50 (mm)", "Carapace width at 75% capture, L75 (mm)"
  ),
  Male = c(
    with_ci(g$Z_per_year[1], g$Z_CI_per_year[1], 3), with_ci(g$M_Hoenig_per_year[1], g$M_CI_per_year[1], 3),
    with_ci(g$F_per_year[1], g$F_CI_per_year[1], 3), with_ci(g$E[1], g$E_CI[1], 3),
    with_ci(g$L50_mm[1], g$L50_CI_mm[1], 2), with_ci(g$L75_mm[1], g$L75_CI_mm[1], 2)
  ),
  Female = c(
    with_ci(g$Z_per_year[2], g$Z_CI_per_year[2], 3), with_ci(g$M_Hoenig_per_year[2], g$M_CI_per_year[2], 3),
    with_ci(g$F_per_year[2], g$F_CI_per_year[2], 3), with_ci(g$E[2], g$E_CI[2], 3),
    with_ci(g$L50_mm[2], g$L50_CI_mm[2], 2), with_ci(g$L75_mm[2], g$L75_CI_mm[2], 2)
  ),
  Combined = c(
    with_ci(g$Z_per_year[3], g$Z_CI_per_year[3], 3), with_ci(g$M_Hoenig_per_year[3], g$M_CI_per_year[3], 3),
    with_ci(g$F_per_year[3], g$F_CI_per_year[3], 3), with_ci(g$E[3], g$E_CI[3], 3),
    with_ci(g$L50_mm[3], g$L50_CI_mm[3], 2), with_ci(g$L75_mm[3], g$L75_CI_mm[3], 2)
  )
)

write.csv(table_3, "results/tables/Table_3.csv", row.names = FALSE)
write.csv(table_4, "results/tables/Table_4.csv", row.names = FALSE)

print(table_3)
print(table_4)
