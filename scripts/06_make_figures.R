# Builds Figures 2-7.
source("scripts/helpers.R")
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(TropFishR)

crabs <- read_crab_data(with_condition = TRUE)
table_2 <- read.csv("results/tables/Table_2.csv", stringsAsFactors = FALSE)
condition_tests <- read.csv("results/tables/Table_S5.csv", stringsAsFactors = FALSE)
growth <- read.csv("results/tables/supporting/growth_parameters_full.csv", stringsAsFactors = FALSE)
catch_points <- read.csv("results/tables/supporting/catch_curve_points.csv", stringsAsFactors = FALSE)

sex_colours <- c(Male = "#1F77B4", Female = "#D62728")
combined_colour <- "#1B7F1B"

theme_paper <- function(base_size = 12) {
  theme_classic(base_size = base_size, base_family = "Times") +
    theme(
      text = element_text(color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.45),
      axis.ticks = element_line(color = "black", linewidth = 0.35),
      legend.position = "top",
      legend.title = element_blank(),
      legend.key = element_blank(),
      plot.tag = element_text(face = "bold", size = base_size + 1),
      plot.tag.position = c(0.015, 0.985),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black")
    )
}

panel_label <- function(tag) {
  annotate("text", x = -Inf, y = Inf, label = tag, hjust = -0.35, vjust = 1.25,
           family = "Times", fontface = "bold", size = 4.3)
}

save_figure <- function(plot, name, width = 7.2, height = 4.8) {
  dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
  file <- file.path("results/figures", paste0(name, ".png"))
  ragg::agg_png(file, width = width, height = height, units = "in", res = 300, background = "white")
  print(plot)
  dev.off()
}

save_base_figure <- function(draw, name, width = 8.0, height = 8.8) {
  dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
  file <- file.path("results/figures", paste0(name, ".png"))
  ragg::agg_png(file, width = width, height = height, units = "in", res = 300, background = "white")
  draw()
  dev.off()
}

data_for <- function(sex_label) {
  if (sex_label == "Combined") return(crabs)
  filter(crabs, Sex_Label == sex_label)
}

# Figure 2

figure_2 <- ggplot(crabs, aes(CW_mm, colour = Sex_Label, fill = Sex_Label)) +
  geom_density(alpha = 0.16, linewidth = 1.0) +
  geom_rug(alpha = 0.22, linewidth = 0.18, sides = "b") +
  scale_colour_manual(values = sex_colours) +
  scale_fill_manual(values = sex_colours) +
  labs(x = "Carapace width (mm)", y = "Kernel density") +
  coord_cartesian(xlim = range(crabs$CW_mm) + c(-0.5, 0.5), clip = "off") +
  theme_paper() +
  theme(legend.position = "inside", legend.position.inside = c(0.94, 0.92), legend.justification = c(1, 1))

# Figure 3

curve_points <- expand_grid(
  CW_mm = seq(floor(min(crabs$CW_mm)), ceiling(max(crabs$CW_mm)), length.out = 300),
  Group = factor(c("Male", "Female", "Combined"), levels = c("Male", "Female", "Combined"))
) |>
  left_join(mutate(table_2, Group = factor(Group, levels = c("Male", "Female", "Combined"))), by = "Group") |>
  mutate(BW_g = a * CW_mm^b)

equation_label <- function(group) {
  row <- filter(table_2, Group == group)
  sprintf("%s: BW = %.7f (CW)^%.3f, R2 = %.3f, n = %d", group, row$a, row$b, row$R2, row$N)
}

figure_3 <- ggplot() +
  geom_point(data = crabs, aes(CW_mm, BW_g, colour = Sex_Label), alpha = 0.55, size = 1.55, show.legend = FALSE) +
  geom_line(data = curve_points, aes(CW_mm, BW_g, colour = Group), linewidth = 0.75, linetype = "dashed") +
  annotate("text", x = min(crabs$CW_mm), y = max(crabs$BW_g) * seq(0.96, 0.70, length.out = 3),
           label = sapply(c("Male", "Female", "Combined"), equation_label), hjust = 0, vjust = 1, size = 3.2, family = "Times") +
  scale_colour_manual(values = c(sex_colours, Combined = combined_colour)) +
  labs(x = "Carapace width (mm)", y = "Body weight (g)") +
  theme_paper() +
  theme(legend.position = "inside", legend.position.inside = c(0.96, 0.06), legend.justification = c(1, 0))

# Figure 4

p_label <- function(p) if (grepl("^<", p)) paste("p", p) else paste("p =", p)

morphometric_panel <- function(variable, y_label, p_value, tag) {
  ggplot(crabs, aes(Sex_Label, .data[[variable]], colour = Sex_Label, fill = Sex_Label)) +
    geom_violin(width = 0.72, alpha = 0.14, linewidth = 0.55, trim = TRUE) +
    geom_boxplot(width = 0.22, alpha = 0.88, outlier.shape = NA, linewidth = 0.45) +
    geom_jitter(width = 0.08, alpha = 0.22, size = 0.55) +
    annotate("text", x = 1.5, y = max(crabs[[variable]], na.rm = TRUE), label = p_label(p_value), family = "Times", size = 3.5) +
    scale_colour_manual(values = sex_colours) +
    scale_fill_manual(values = sex_colours) +
    labs(x = NULL, y = y_label) +
    guides(colour = "none", fill = "none") +
    panel_label(tag) +
    theme_paper()
}

p_for <- function(variable) condition_tests$p_value[condition_tests$Variable == variable]

figure_4 <-
  morphometric_panel("CW_mm", "Carapace width (mm)", p_for("Carapace width, mm"), "(a)") +
  morphometric_panel("BW_g", "Body weight (g)", p_for("Body weight, g"), "(b)") +
  morphometric_panel("Wr", expression(Relative~weight~(W[r])), p_for("Relative weight"), "(c)")

# Figure 5

growth_fit_panel <- function(sex_label, tag) {
  lfq <- build_lfq(data_for(sex_label)) |> lfqRestructure(MA = 5)
  lfq$midLengths <- lfq$midLengths * 10
  row <- filter(growth, Sex == sex_label)
  par(mar = c(3.4, 4.6, 2.1, 1.2), family = "Times")
  plot(
    lfq, Fname = "rcounts",
    par = list(Linf = row$Linf_mm, K = row$K_per_year, t_anchor = row$t_anchor, C = 0, ts = 0),
    curve.col = "#B2182B", hist.sc = 0.58, hist.col = c("white", "grey25", "white", "grey70"), image.col = NA,
    date.axis = "modern", date.format = "%b %Y", xlab = "", ylab = "Carapace width class (mm)",
    xlim = range(lfq$dates) + c(-25, 25), ylim = range(lfq$midLengths, na.rm = TRUE) + c(-1.5, 1.5)
  )
  mtext(tag, side = 3, adj = 0, line = 0.35, font = 2, cex = 1.05)
  mtext(sex_label, side = 3, adj = 0.5, line = 0.35, font = 2, cex = 1.05)
}

draw_figure_5 <- function() {
  layout(matrix(1:3, ncol = 1))
  growth_fit_panel("Male", "(a)")
  growth_fit_panel("Female", "(b)")
  growth_fit_panel("Combined", "(c)")
}

# Figure 6

catch_curve_fit <- catch_points |>
  filter(Selected) |>
  group_by(Sex) |>
  group_modify(~ {
    fit <- lm(lnC_dt ~ Relative_age, data = .x)
    grid <- data.frame(Relative_age = seq(min(.x$Relative_age), max(.x$Relative_age), length.out = 80))
    grid$lnC_dt <- predict(fit, newdata = grid)
    grid
  }) |>
  ungroup()

catch_curve_panel <- function(sex_label, tag) {
  z <- growth$Z_per_year[growth$Sex == sex_label]
  ggplot(filter(catch_points, Sex == sex_label), aes(Relative_age, lnC_dt)) +
    geom_point(aes(fill = Selected), shape = 21, colour = "black", size = 2.2, stroke = 0.35) +
    geom_line(data = filter(catch_curve_fit, Sex == sex_label), colour = "#B2182B", linewidth = 0.9, linetype = "longdash") +
    scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "#B2182B"), labels = c("Not fitted", "Fitted")) +
    annotate("text", x = Inf, y = Inf, label = sprintf("italic(Z) == %.3f~yr^{-1}", z), parse = TRUE, hjust = 1.08, vjust = 1.5, family = "Times", size = 3.5) +
    labs(x = "Relative age (year)", y = "ln(C/dt)") +
    panel_label(tag) +
    theme_paper()
}

figure_6 <- (catch_curve_panel("Male", "(a)") + catch_curve_panel("Female", "(b)") + catch_curve_panel("Combined", "(c)")) +
  plot_layout(guides = "collect") & theme(legend.position = "top")

# Figure 7

capture_probability_panel <- function(sex_label, tag) {
  row <- filter(growth, Sex == sex_label)
  lfq <- build_lfq(data_for(sex_label))
  lfq$par <- list(Linf = row$Linf_mm / 10, K = row$K_per_year, t0 = 0, C = 0, ts = 0)
  lfq$Linf <- row$Linf_mm / 10
  lfq$K <- row$K_per_year
  lfq$t0 <- 0
  curve <- catchCurve(lfq, catch_columns = seq_len(ncol(lfq$catch)), calc_ogive = TRUE, auto = TRUE, plot = FALSE)

  observed <- rep(NA_real_, length(curve$midLengths))
  observed[seq_along(curve$Sobs)] <- curve$Sobs
  panel_data <- tibble(CW_mid_mm = curve$midLengths * 10, Observed = observed, Fitted = curve$Sest)
  l50 <- curve$L50 * 10
  l75 <- curve$L75 * 10

  ggplot(panel_data, aes(CW_mid_mm)) +
    geom_hline(yintercept = c(0.50, 0.75), colour = "#B8B8B8", linewidth = 0.35, linetype = "dotted") +
    geom_point(aes(y = Observed), shape = 21, size = 2.1, stroke = 0.45, fill = "white", colour = "#333333", na.rm = TRUE) +
    geom_line(aes(y = Fitted), colour = "#1A1A1A", linewidth = 1.05, na.rm = TRUE) +
    geom_vline(xintercept = l50, colour = "#B2182B", linewidth = 0.65, linetype = "longdash") +
    geom_vline(xintercept = l75, colour = "#2166AC", linewidth = 0.55, linetype = "dotdash") +
    annotate("point", x = l50, y = 0.50, shape = 21, size = 2.8, fill = "#B2182B", colour = "black") +
    annotate("point", x = l75, y = 0.75, shape = 21, size = 2.8, fill = "#2166AC", colour = "black") +
    annotate("text", x = Inf, y = 0.17, label = sprintf("L50 = %.1f mm\nL75 = %.1f mm", l50, l75), hjust = 1.02, vjust = 0, family = "Times", size = 3.1) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    labs(x = "Carapace width (mm)", y = "Capture probability") +
    panel_label(tag) +
    theme_paper()
}

figure_7 <- capture_probability_panel("Male", "(a)") + capture_probability_panel("Female", "(b)") + capture_probability_panel("Combined", "(c)")

# save everything

save_figure(figure_2, "Figure_2", 7.2, 4.8)
save_figure(figure_3, "Figure_3", 7.2, 4.8)
save_figure(figure_4, "Figure_4", 8.4, 4.4)
save_base_figure(draw_figure_5, "Figure_5", 8.0, 8.8)
save_figure(figure_6, "Figure_6", 9.0, 3.7)
save_figure(figure_7, "Figure_7", 9.0, 3.7)

cat("Figures written to results/figures\n")
