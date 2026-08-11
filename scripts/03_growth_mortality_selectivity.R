# ELEFAN_GA growth + catch-curve mortality + selectivity ogive (Pauly 1984 /
# Sparre & Venema 1998), by sex and pooled, with 500 monthly-stratified
# bootstrap resamples for CIs (Schwamborn et al. 2019). Script 04 takes the
# bootstrap medians from here and rebuilds Table 3 / Table 4.
source("scripts/helpers.R")
library(dplyr)
library(TropFishR)

crabs <- read_crab_data(with_condition = TRUE)

bin_size_cm <- 0.2
ga_settings <- list(popSize = 45, maxiter = 45, run = 25, MA = 5)
n_bootstrap <- 500

# search bounds follow Pauly (1985): keep K away from the low-value drift
# that unconstrained ELEFAN score maximisation tends toward
search_bounds <- function(lmax_cm) {
  list(
    low = list(Linf = lmax_cm * 1.01, K = 0.30, t_anchor = 0, C = 0, ts = 0),
    high = list(Linf = lmax_cm * 1.35, K = 1.50, t_anchor = 1, C = 0, ts = 1)
  )
}

powell_wetherall_linf <- function(lfq) {
  pooled <- rowSums(lfq$catch)
  present <- which(pooled > 0)
  if (length(present) < 5) return(list(linf_cm = NA_real_, interval = NA_character_))

  modal <- which.max(pooled)
  upper <- present[present >= modal]
  upper <- upper[rev(cumsum(rev(pooled[upper]))) >= 3]
  if (length(upper) < 4) upper <- tail(present, 4)
  interval <- c(min(upper), max(upper))

  fit <- try(powell_wetherall(lfq, catch_columns = seq_len(ncol(lfq$catch)), reg_int = interval, savePlots = FALSE), silent = TRUE)
  if (inherits(fit, "try-error")) return(list(linf_cm = NA_real_, interval = paste(interval, collapse = "-")))
  list(linf_cm = fit$Linf_est, interval = paste(interval, collapse = "-"))
}

fit_growth_and_mortality <- function(sex_code, sex_label, seed) {
  data <- subset_by_sex(crabs, sex_code)
  lfq <- build_lfq(data, bin_size_cm)
  lmax_cm <- max(data$CW_mm) / 10
  bounds <- search_bounds(lmax_cm)
  pw <- powell_wetherall_linf(lfq)

  ga <- ELEFAN_GA(
    lfq, seasonalised = FALSE, low_par = bounds$low, up_par = bounds$high,
    popSize = ga_settings$popSize, maxiter = ga_settings$maxiter, run = ga_settings$run,
    MA = ga_settings$MA, seed = seed, monitor = FALSE, plot = FALSE, plot.score = FALSE
  )
  sa <- ELEFAN_SA(
    lfq, seasonalised = FALSE, init_par = ga$par, low_par = bounds$low, up_par = bounds$high,
    SA_time = 20, MA = ga_settings$MA, verbose = FALSE, plot = FALSE, plot.score = FALSE
  )

  par <- ga$par
  par$C <- 0
  par$ts <- 0
  lfq$par <- par
  lfq$Linf <- par$Linf
  lfq$K <- par$K
  lfq$t0 <- 0

  catch_curve <- catchCurve(lfq, catch_columns = seq_len(ncol(lfq$catch)), calc_ogive = TRUE, auto = TRUE, plot = FALSE)
  tmax <- 3 / par$K
  m_hoenig <- hoenig_m(tmax)
  f <- max(0, catch_curve$Z - m_hoenig)

  row <- tibble(
    Sex = sex_label,
    N = nrow(data),
    Lmax_mm = lmax_cm * 10,
    Powell_Wetherall_Linf_mm = pw$linf_cm * 10,
    Powell_Wetherall_interval = pw$interval,
    Empirical_Linf_mm = (lmax_cm / 0.95) * 10,
    Linf_mm = par$Linf * 10,
    K_per_year = par$K,
    t_anchor = par$t_anchor,
    Phi_prime = growth_performance(par$Linf * 10, par$K),
    Rn_GA = ga$Rn_max,
    SA_Linf_mm = sa$par$Linf * 10,
    SA_K_per_year = sa$par$K,
    Rn_SA = sa$Rn_max,
    Z_per_year = catch_curve$Z,
    M_Hoenig_per_year = m_hoenig,
    M_Pauly_28C_per_year = pauly_m(par$Linf, par$K),
    F_per_year = f,
    E = f / catch_curve$Z,
    L50_mm = catch_curve$L50 * 10,
    L75_mm = catch_curve$L75 * 10,
    Tmax_years = tmax
  )

  list(lfq = lfq, row = row)
}

failed_replicate <- function(sex_label, i) {
  tibble(
    Sex = sex_label, Bootstrap = i, Linf_mm = NA_real_, K_per_year = NA_real_,
    Phi_prime = NA_real_, Rn = NA_real_, Z_per_year = NA_real_, M_Hoenig_per_year = NA_real_,
    F_per_year = NA_real_, E = NA_real_, L50_mm = NA_real_, L75_mm = NA_real_, Success = FALSE
  )
}

bootstrap_replicate <- function(sex_code, sex_label, bounds, seed, i) {
  data <- subset_by_sex(crabs, sex_code)
  monthly <- split(data, data$Sample_Date)

  set.seed(seed + i)
  resampled <- bind_rows(lapply(monthly, \(m) m[sample.int(nrow(m), replace = TRUE), ]))

  lfq <- try(build_lfq(resampled, bin_size_cm), silent = TRUE)
  if (inherits(lfq, "try-error")) return(failed_replicate(sex_label, i))

  ga <- try(ELEFAN_GA(
    lfq, seasonalised = FALSE, low_par = bounds$low, up_par = bounds$high,
    popSize = ga_settings$popSize, maxiter = ga_settings$maxiter, run = ga_settings$run,
    MA = ga_settings$MA, seed = seed + i, monitor = FALSE, plot = FALSE, plot.score = FALSE
  ), silent = TRUE)
  if (inherits(ga, "try-error")) return(failed_replicate(sex_label, i))

  lfq$par <- ga$par
  lfq$Linf <- ga$par$Linf
  lfq$K <- ga$par$K
  lfq$t0 <- 0

  catch_curve <- try(catchCurve(lfq, catch_columns = seq_len(ncol(lfq$catch)), calc_ogive = TRUE, auto = TRUE, plot = FALSE), silent = TRUE)
  if (inherits(catch_curve, "try-error") || is.na(catch_curve$Z)) return(failed_replicate(sex_label, i))

  m_hoenig <- hoenig_m(3 / ga$par$K)
  f <- max(0, catch_curve$Z - m_hoenig)

  tibble(
    Sex = sex_label, Bootstrap = i, Linf_mm = ga$par$Linf * 10, K_per_year = ga$par$K,
    Phi_prime = growth_performance(ga$par$Linf * 10, ga$par$K), Rn = ga$Rn_max,
    Z_per_year = catch_curve$Z, M_Hoenig_per_year = m_hoenig, F_per_year = f,
    E = f / catch_curve$Z, L50_mm = catch_curve$L50 * 10, L75_mm = catch_curve$L75 * 10, Success = TRUE
  )
}

run_bootstrap <- function(sex_code, sex_label, lmax_cm, seed) {
  bounds <- search_bounds(lmax_cm)
  cores <- max(1, min(7, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE))
  replicates <- if (.Platform$OS.type == "unix" && cores > 1) {
    parallel::mclapply(seq_len(n_bootstrap), \(i) bootstrap_replicate(sex_code, sex_label, bounds, seed, i), mc.cores = cores)
  } else {
    lapply(seq_len(n_bootstrap), \(i) bootstrap_replicate(sex_code, sex_label, bounds, seed, i))
  }
  bind_rows(replicates)
}

groups <- list(
  Male = list(code = "M", seed_fit = 321, seed_boot = 7100),
  Female = list(code = "F", seed_fit = 654, seed_boot = 8100),
  Combined = list(code = "Combined", seed_fit = 987, seed_boot = 9100)
)

fits <- lapply(names(groups), function(label) fit_growth_and_mortality(groups[[label]]$code, label, groups[[label]]$seed_fit))
names(fits) <- names(groups)

bootstraps <- lapply(names(groups), function(label) {
  run_bootstrap(groups[[label]]$code, label, fits[[label]]$row$Lmax_mm / 10, groups[[label]]$seed_boot)
}) |>
  bind_rows()

growth_parameters_full <- bind_rows(lapply(fits, `[[`, "row")) |> round_numeric(3)

dir.create("results/tables/supporting", recursive = TRUE, showWarnings = FALSE)
write.csv(growth_parameters_full, "results/tables/supporting/growth_parameters_full.csv", row.names = FALSE, na = "")
write.csv(round_numeric(bootstraps, 4), "results/tables/supporting/elefan_bootstrap_replicates.csv", row.names = FALSE, na = "")

print(growth_parameters_full)
