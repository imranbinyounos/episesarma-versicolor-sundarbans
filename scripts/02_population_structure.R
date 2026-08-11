# sex ratio, size/weight summary, CW-BW relationship, condition indices
# -> Table 1, Table 2, Tables S1-S5
source("scripts/helpers.R")
library(dplyr)
library(tidyr)

crabs <- read_crab_data()

# CW-BW relationship, by sex and pooled
fit_cw_bw <- function(data, group_name) {
  model <- lm(log10_BW ~ log10_CW, data = data)
  info <- summary(model)
  ci <- confint(model)
  slope <- coef(model)[["log10_CW"]]
  slope_se <- info$coefficients["log10_CW", "Std. Error"]
  t_stat <- (slope - 3) / slope_se
  p_val <- 2 * pt(abs(t_stat), df.residual(model), lower.tail = FALSE)

  tibble(
    Group = group_name,
    N = nrow(data),
    a = 10 ^ coef(model)[["(Intercept)"]],
    a_95_CI = sprintf("%.5f-%.5f", 10^ci["(Intercept)", 1], 10^ci["(Intercept)", 2]),
    b = round(slope, 3),
    b_95_CI = sprintf("%.3f-%.3f", ci["log10_CW", 1], ci["log10_CW", 2]),
    R2 = round(info$r.squared, 3),
    t_b_eq_3 = round(t_stat, 3),
    p_b_eq_3 = p_value_text(p_val),
    Allometry = case_when(
      ci["log10_CW", 2] < 3 ~ "Negative allometric",
      ci["log10_CW", 1] > 3 ~ "Positive allometric",
      TRUE ~ "Isometry not rejected"
    )
  )
}

cw_bw_table <- bind_rows(
  fit_cw_bw(filter(crabs, Sex_Label == "Male"), "Male"),
  fit_cw_bw(filter(crabs, Sex_Label == "Female"), "Female"),
  fit_cw_bw(crabs, "Combined")
) |>
  mutate(a = signif(a, 4)) |>
  select(Group, N, a, a_95_CI, b, b_95_CI, R2, t_b_eq_3, p_b_eq_3, Allometry)

# Wr uses the pooled regression as the standard-weight curve
pooled_model <- lm(log10_BW ~ log10_CW, data = crabs)
crabs <- crabs |>
  mutate(
    Standard_BW_g = 10 ^ predict(pooled_model, newdata = crabs),
    Wr = 100 * BW_g / Standard_BW_g
  )
write.csv(crabs, "data/analysis_data_with_condition.csv", row.names = FALSE, na = "")

# Table 1
morphometric_summary <- function(data, label) {
  tibble(
    Group = label,
    N = nrow(data),
    CW_mean_SD_mm = mean_sd_text(data$CW_mm),
    CW_range_mm = range_text(data$CW_mm),
    BW_mean_SD_g = mean_sd_text(data$BW_g),
    BW_range_g = range_text(data$BW_g),
    Fulton_K_mean_SD = mean_sd_text(data$Fulton_K, 4),
    Wr_mean_SD = mean_sd_text(data$Wr, 2)
  )
}

table_1 <- bind_rows(
  morphometric_summary(crabs, "Overall"),
  morphometric_summary(filter(crabs, Sex_Label == "Male"), "Male"),
  morphometric_summary(filter(crabs, Sex_Label == "Female"), "Female")
)

# does the CW-BW relationship differ between sexes?
ancova_model <- lm(log10_BW ~ log10_CW * Sex_Label, data = crabs)
ancova_table <- as.data.frame(anova(ancova_model)) |>
  tibble::rownames_to_column("Source") |>
  transmute(
    Source = recode(Source, "log10_CW" = "log10 CW", "Sex_Label" = "Sex", "log10_CW:Sex_Label" = "log10 CW x Sex"),
    df = Df,
    SS = round(`Sum Sq`, 5),
    MS = round(`Mean Sq`, 5),
    F_value = round(`F value`, 3),
    p_value = p_value_text(`Pr(>F)`)
  )

# Welch's t-tests for sex differences
sex_test <- function(variable, label) {
  test <- t.test(as.formula(paste(variable, "~ Sex_Label")), data = crabs)
  tibble(
    Variable = label,
    Male_mean = round(mean(crabs[[variable]][crabs$Sex_Label == "Male"], na.rm = TRUE), 4),
    Female_mean = round(mean(crabs[[variable]][crabs$Sex_Label == "Female"], na.rm = TRUE), 4),
    t = round(unname(test$statistic), 3),
    df = round(unname(test$parameter), 1),
    p_value = p_value_text(test$p.value)
  )
}

condition_tests <- bind_rows(
  sex_test("CW_mm", "Carapace width, mm"),
  sex_test("BW_g", "Body weight, g"),
  sex_test("Wr", "Relative weight"),
  sex_test("Fulton_K", "Fulton's K")
)

# sex ratio, monthly and overall, chi-square vs 1:1
chi_sq_1_1 <- function(male, female) {
  expected <- (male + female) / 2
  (male - expected)^2 / expected + (female - expected)^2 / expected
}

sex_ratio_monthly <- crabs |>
  count(Sample_Date, Month_Label, Sex, name = "N") |>
  pivot_wider(names_from = Sex, values_from = N, values_fill = 0) |>
  arrange(Sample_Date) |>
  transmute(
    Month_Label,
    Male = M,
    Female = F,
    Total = M + F,
    Sex_Ratio_MF = paste0(M, ":", F),
    Chi_square = round(chi_sq_1_1(M, F), 3),
    p_value = p_value_text(pchisq(chi_sq_1_1(M, F), df = 1, lower.tail = FALSE))
  )

overall_male <- sum(crabs$Sex == "M")
overall_female <- sum(crabs$Sex == "F")
overall_chi <- chi_sq_1_1(overall_male, overall_female)

sex_ratio_table <- bind_rows(
  sex_ratio_monthly,
  tibble(
    Month_Label = "Overall",
    Male = overall_male,
    Female = overall_female,
    Total = overall_male + overall_female,
    Sex_Ratio_MF = paste0(overall_male, ":", overall_female),
    Chi_square = round(overall_chi, 3),
    p_value = p_value_text(pchisq(overall_chi, df = 1, lower.tail = FALSE))
  )
)

site_summary <- crabs |>
  group_by(Site, Sex_Label) |>
  group_modify(~ morphometric_summary(.x, as.character(.y$Sex_Label))) |>
  ungroup() |>
  rename(Sex = Group) |>
  select(Site, Sex, N, CW_mean_SD_mm, CW_range_mm, BW_mean_SD_g, BW_range_g, Fulton_K_mean_SD, Wr_mean_SD)

condition_summary_group <- function(data, label) {
  tibble(
    Group = label,
    N = nrow(data),
    Wr_mean_SD = mean_sd_text(data$Wr),
    Wr_range = range_text(data$Wr),
    Fulton_K_mean_SD = mean_sd_text(data$Fulton_K, 4),
    Fulton_K_range = range_text(data$Fulton_K, 4)
  )
}

condition_summary <- bind_rows(
  condition_summary_group(crabs, "Overall"),
  condition_summary_group(filter(crabs, Sex_Label == "Male"), "Male"),
  condition_summary_group(filter(crabs, Sex_Label == "Female"), "Female")
)

write.csv(table_1, "results/tables/Table_1.csv", row.names = FALSE)
write.csv(cw_bw_table, "results/tables/Table_2.csv", row.names = FALSE)
write.csv(sex_ratio_table, "results/tables/Table_S1.csv", row.names = FALSE)
write.csv(site_summary, "results/tables/Table_S2.csv", row.names = FALSE)
write.csv(ancova_table, "results/tables/Table_S3.csv", row.names = FALSE)
write.csv(condition_summary, "results/tables/Table_S4.csv", row.names = FALSE)
write.csv(condition_tests, "results/tables/Table_S5.csv", row.names = FALSE)

print(table_1)
print(cw_bw_table)
