# Group summary plots - 12C fit with one kel per subject (02_fit_shared_kel.R)
# Barbara Verhaar
#
# Compares the donor FMT arm with the autologous (control) arm. kel is assumed equal
# at both visits and is not tested. See docs/pk-model.md, "Output files".

# Libraries
suppressMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(grid)
  library(ggthemes)
  library(stringr)
  library(ggpubr)
})

# Get functions
source("scripts/assets/pk_equations.R")
source("scripts/assets/stats.R")
source("scripts/assets/theme_publication.R")
source("scripts/assets/palettes.R")

# Plot labels: readable names and consistent colors.
VISIT_LABELS <- c(baseline = "Baseline (wk0)", week6 = "Week 6 (wk6)")
GROUP_LABELS <- c(Autologous = "Autologous FMT", Donor = "Donor FMT")
# Arm hue, visit lightness (scripts/assets/palettes.R)
GROUP_COLORS <- ARM_COLORS
GROUP_VISIT_COLORS <- arm_visit_colors(VISIT_LEVELS)
GROUP_VISIT_LABELS <- setNames(paste(GROUP_LABELS[sub("_.*", "", names(GROUP_VISIT_COLORS))],
                                     VISIT_LABELS[sub(".*?_", "", names(GROUP_VISIT_COLORS))], sep = ", "),
                               names(GROUP_VISIT_COLORS))
VISIT_LINETYPES <- c(baseline = "dashed", week6 = "solid")
GROUP_VISIT_LINE_COLORS <- arm_visit_colors(VISIT_LEVELS, idx = c(2, 3))
FINE_T_GROUP <- seq(0, 400, by = 2)
# Inclusion cutoff for the plots and statistics
R2_INCLUDE_MIN <- 0.7

# Shared-kel fits, one row per subject x visit
shared <- read_csv("results/01_shared_kel/shared_kel_fits.csv", show_col_types = FALSE)
results <- bind_rows(
  shared %>% transmute(subject_id, visit = "baseline", model = model_b, ka = ka_b, kel = kel_shared, F = F_b,
                       f_delayed = f_delayed_b, t_lag = t_lag_b, r2 = r2_b, kel_at_bound),
  shared %>% transmute(subject_id, visit = "week6",    model = model_i, ka = ka_i, kel = kel_shared, F = F_i,
                       f_delayed = f_delayed_i, t_lag = t_lag_i, r2 = r2_i, kel_at_bound)
)
covariates <- read_csv("data/processed/ffit_covariates.csv", show_col_types = FALSE)

OUT_DIR <- "results/01_shared_kel/group_summary"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Completers: a body weight at both visits
completers <- covariates %>% filter(!is.na(bw_kg)) %>% count(subject_id) %>% filter(n == 2) %>% pull(subject_id)

fits <- results %>%
  left_join(covariates %>% select(subject_id, visit, bw_kg, vd_L, sex, group), by = c("subject_id", "visit")) %>%
  filter(!is.na(ka))

fits <- fits %>%
  filter(!is.na(group)) %>%
  mutate(
    Vd = vd_L,
    completed = subject_id %in% completers,
    dose_mg = 1000 * bw_kg,
    visit = factor(visit, levels = VISIT_LEVELS),
    group = factor(group, levels = GROUP_LEVELS),
    # Reliable: kel away from its bounds and R2 >= R2_INCLUDE_MIN
    reliable = !kel_at_bound & r2 >= R2_INCLUDE_MIN
  )

reliable_fits <- fits %>% filter(reliable)
# Completers with a reliable fit at both visits
paired_ids   <- reliable_fits %>% filter(completed) %>% count(subject_id) %>% filter(n == 2) %>% pull(subject_id)
summary_fits <- reliable_fits

cat("=== Inclusion ===\n")
cat("Curves fitted:", nrow(fits), "| reliable (R2 >=", R2_INCLUDE_MIN, "and kel inside its bounds):", nrow(reliable_fits),
    "| subjects reliable at both visits:", length(paired_ids), "\n")
excluded <- fits %>% filter(!reliable) %>% select(subject_id, group, visit, r2, kel_at_bound)
if (nrow(excluded) > 0) { cat("\nExcluded curves:\n"); print(as.data.frame(excluded), digits = 3) }

# ---- Volume of distribution (Vd) by group ---------------------------------
# Vd is measured, so it is not gated on `reliable`

vd_data <- fits %>% filter(completed) %>% distinct(subject_id, group, visit, sex, Vd)

p_vd <- ggplot(vd_data, aes(group, Vd, fill = paste(group, visit, sep = "_"))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5, position = position_dodge(width = 0.6)) +
  # group = visit keeps two dodge slots when shape = sex
  geom_jitter(aes(shape = sex, group = visit), position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.6),
              size = 1.8, alpha = 0.8, color = "black") +
  scale_x_discrete(labels = GROUP_LABELS) +
  scale_fill_manual(values = GROUP_VISIT_COLORS, labels = GROUP_VISIT_LABELS, name = NULL) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(shape = NA))) +
  labs(title = "Extracellular fluid volume",
       x = NULL, y = "Vd (L)", shape = "Sex") +
  theme_Publication() + theme(legend.box = "vertical")

ggsave(file.path(OUT_DIR, "group_vd_boxplot.pdf"), p_vd, width = 6, height = 5, dpi = 150)
cat("\nSaved", file.path(OUT_DIR, "group_vd_boxplot.pdf"), "\n")

# ---- Fit quality (R2) ------------------------------------------------------
# Not gated on `reliable` (which filters on r2 itself): a whole-cohort QC view.
R2_RELIABLE_MIN <- 0.70   # same as R2_INCLUDE_MIN

r2_data <- fits %>% filter(completed, !is.na(r2)) %>% transmute(subject_id, group, visit, r2)

p_r2 <- ggplot(r2_data, aes(visit, r2, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5, position = position_dodge(width = 0.6)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.6),
             size = 1.2, alpha = 0.6, color = "black") +
  geom_hline(yintercept = R2_RELIABLE_MIN, linetype = "dashed", color = "grey40") +
  scale_x_discrete(labels = VISIT_LABELS) +
  scale_fill_manual(values = GROUP_COLORS, labels = GROUP_LABELS, name = NULL) +
  labs(title = "R2",
       x = NULL, y = expression(R^2)) +
  theme_Publication()

ggsave(file.path(OUT_DIR, "group_r2_boxplot.pdf"), p_r2, width = 7, height = 5, dpi = 150)
cat("\nSaved", file.path(OUT_DIR, "group_r2_boxplot.pdf"), "\n")

# ---- Parameter summary table (mean/SD/SEM/n per group x visit) -------------

summarise_param <- function(param) {
  summary_fits %>%
    group_by(group, visit) %>%
    summarise(
      mean = mean(.data[[param]], na.rm = TRUE),
      sd   = sd(.data[[param]], na.rm = TRUE),
      n    = n(),
      .groups = "drop"
    ) %>%
    mutate(sem = sd / sqrt(n), parameter = param, .before = 1)
}

param_table <- bind_rows(
  summarise_param("ka"),
  summarise_param("F")
) %>% arrange(parameter, group, visit)

write_csv(param_table, file.path(OUT_DIR, "group_parameter_summary.csv"))
cat("\n=== Parameter summary by group x visit (reliable fits only) ===\n")
print(as.data.frame(param_table), digits = 3)

# ---- Boxplot: group x visit distributions for each parameter ---------------
PARAM_LABELS <- c(ka = "ka (1/min)", F = "F")

box_data <- bind_rows(
  summary_fits %>% transmute(subject_id, group, visit, parameter = "ka", value = ka),
  summary_fits %>% transmute(subject_id, group, visit, parameter = "F", value = F)
)

# Paired Wilcoxon on the log ratio within each arm (>= 3 pairs)
param_deltas <- box_data %>%
  pivot_wider(names_from = visit, values_from = value) %>%
  filter(!is.na(baseline), !is.na(week6)) %>%
  mutate(delta = log(week6) - log(baseline))

param_wilcoxon <- param_deltas %>%
  group_by(parameter, group) %>%
  summarise(n_paired = n(), median_delta = median(delta),
            p = if (n() >= 3) tryCatch(wilcox.test(delta)$p.value, error = function(e) NA_real_) else NA_real_,
            .groups = "drop") %>%
  mutate(label = case_when(is.na(p) ~ sprintf("n=%d", n_paired),
                           p < 0.001 ~ sprintf("p<0.001 (n=%d)", n_paired),
                           TRUE ~ sprintf("p=%.3f (n=%d)", p, n_paired)))
write_csv(param_wilcoxon, file.path(OUT_DIR, "group_parameter_wilcoxon.csv"))
cat("\n=== Paired Wilcoxon, week 6 vs baseline within each arm (fitted parameters) ===\n")
print(as.data.frame(param_wilcoxon %>% select(-label)), digits = 3)

# Random-intercept mixed model per parameter (log scale), with the group x visit interaction
param_mixed <- box_data %>%
  group_by(parameter) %>% group_modify(~ mixed_visit_tests(.x, log_scale = TRUE)) %>% ungroup()
param_tests <- param_wilcoxon %>% select(-label) %>% rename(p_wilcoxon = p) %>%
  mutate(group = as.character(group)) %>%
  left_join(param_mixed %>% select(-n_subjects), by = c("parameter", "group")) %>%
  mutate(label = test_label(n_paired, p_wilcoxon, p_lmm), group = factor(group, levels = GROUP_LEVELS))
write_csv(param_tests, file.path(OUT_DIR, "group_parameter_tests.csv"))
cat("\n=== Wilcoxon and LMM side by side (estimates are log ratios, week 6 vs baseline) ===\n")
print(as.data.frame(param_tests %>% select(-label)), digits = 3)

# One PDF per parameter, faceted by arm
plot_param_boxplot <- function(param_name) {
  d <- box_data %>% filter(parameter == param_name)
  if (nrow(d) == 0) return(NULL)
  ann <- param_tests %>% filter(parameter == param_name)
  ggplot(d, aes(visit, value, fill = paste(group, visit, sep = "_"))) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_line(aes(group = subject_id), color = "grey60", linewidth = 0.3, alpha = 0.7) +
    geom_point(size = 1.2, alpha = 0.6, color = "black") +
    geom_text(data = ann, aes(x = 1.5, y = Inf, label = label), vjust = 1.4, size = 2.8, inherit.aes = FALSE) +
    facet_wrap(vars(group), nrow = 1, labeller = labeller(group = GROUP_LABELS)) +
    scale_x_discrete(labels = VISIT_LABELS) +
    # ka on a log axis
    (if (param_name == "ka") scale_y_log10(expand = expansion(mult = c(0.05, 0.15)))
     else scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))) +
    scale_fill_manual(values = GROUP_VISIT_COLORS, guide = "none") +
    labs(subtitle = interaction_subtitle(ann), title = PARAM_LABELS[[param_name]], x = NULL, y = NULL) +
    theme_Publication()
}

for (param_name in c("ka", "F")) {
  p <- plot_param_boxplot(param_name)
  if (!is.null(p)) {
    out_path <- file.path(OUT_DIR, sprintf("group_parameter_boxplot_%s.pdf", param_name))
    ggsave(out_path, p, width = 7, height = 5, dpi = 150)
    cat("\nSaved", out_path, "\n")
  }
}

# ---- Two-wave ("second peak") characteristics by group --------------------
# Exploratory only.

two_wave_rate <- summary_fits %>%
  group_by(group, visit) %>%
  summarise(n = n(), n_two_wave = sum(model == "two_wave"), .groups = "drop") %>%
  mutate(pct_two_wave = round(100 * n_two_wave / n, 1))

write_csv(two_wave_rate, file.path(OUT_DIR, "group_two_wave_rate.csv"))
cat("\n=== two_wave selection rate by group x visit (reliable fits only) ===\n")
print(as.data.frame(two_wave_rate), digits = 3)

two_wave_tbl <- table(summary_fits$group, summary_fits$model == "two_wave")
if (all(dim(two_wave_tbl) == c(2, 2))) {
  fisher_p <- fisher.test(two_wave_tbl)$p.value
  cat("\nFisher's exact test, group x two_wave selection: p =", round(fisher_p, 3), "\n")
}

two_wave_params <- reliable_fits %>% filter(model == "two_wave") %>%
  select(subject_id, group, visit, completed, t_lag, f_delayed)
write_csv(two_wave_params, file.path(OUT_DIR, "group_two_wave_params.csv"))
two_wave_completed <- two_wave_params %>% filter(subject_id %in% paired_ids)

if (nrow(two_wave_completed) >= 4) {
  p_two_wave <- two_wave_completed %>%
    pivot_longer(c(t_lag, f_delayed), names_to = "parameter", values_to = "value") %>%
    filter(!is.na(value)) %>%
    ggplot(aes(group, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.08, size = 1.4, alpha = 0.7, color = "black") +
    stat_compare_means(method = "wilcox.test", label = "p.format", size = 3) +
    facet_wrap(vars(parameter), scales = "free_y",
               labeller = labeller(parameter = c(t_lag = "t_lag (min)", f_delayed = "f_delayed"))) +
    scale_x_discrete(labels = GROUP_LABELS) +
    scale_fill_manual(values = GROUP_COLORS, labels = GROUP_LABELS, name = NULL) +
    labs(title = sprintf("Two-wave characteristics by arm (exploratory, n=%d curves)", nrow(two_wave_completed)),
         x = NULL, y = NULL) +
    theme_Publication()
  ggsave(file.path(OUT_DIR, "group_two_wave_boxplot.pdf"), p_two_wave, width = 7, height = 4.5, dpi = 150)
  cat("\nSaved", file.path(OUT_DIR, "group_two_wave_boxplot.pdf"), "\n")
} else {
  cat("\nToo few two_wave fits to plot a group comparison (n =", nrow(two_wave_completed), ")\n")
}

# ---- Average concentration-time curves per group x visit -------------------
# Wave structure, ka, kel and F from the shared-kel fit
curve_matrix <- function(group_val, vis, completed_only = TRUE) {
  sub <- (if (completed_only) summary_fits else reliable_fits) %>% filter(group == group_val, visit == vis)
  if (nrow(sub) == 0) return(NULL)

  conc_list <- sub %>% pmap(function(...) {
    r <- list(...)
    if (r$model == "two_wave") {
      simA <- function(t, dose) bateman_conc(t, r$ka, r$kel, r$F, dose, r$Vd)
      simulate_lagged_dose(simA, FINE_T_GROUP, r$dose_mg, r$f_delayed, r$t_lag)
    } else {
      bateman_conc(FINE_T_GROUP, r$ka, r$kel, r$F, r$dose_mg, r$Vd)
    }
  })
  conc_mat <- do.call(cbind, conc_list)
  colnames(conc_mat) <- sub$subject_id
  conc_mat
}

# Pointwise Harrell-Davis median (rows = time points, columns = subjects)
hd_median_rows <- function(m) {
  n <- ncol(m)
  w <- diff(pbeta(0:n / n, (n + 1) / 2, (n + 1) / 2))
  drop(crossprod(apply(m, 1, sort), w))
}

BOOT_N    <- 1000
BOOT_SEED <- 1

average_curve <- function(group_val, vis) {
  conc_mat <- curve_matrix(group_val, vis)
  if (is.null(conc_mat)) return(NULL)
  n <- ncol(conc_mat)

  # 95% percentile bootstrap CI of the median: resample subjects (columns).
  set.seed(BOOT_SEED)
  boot <- replicate(BOOT_N, hd_median_rows(conc_mat[, sample.int(n, replace = TRUE), drop = FALSE]))
  ci   <- apply(boot, 1, quantile, probs = c(0.025, 0.975))
  sem  <- apply(conc_mat, 1, sd) / sqrt(n)
  mean_conc <- rowMeans(conc_mat)

  tibble(
    time_min    = FINE_T_GROUP,
    median_conc = hd_median_rows(conc_mat),
    median_lo   = ci[1, ],
    median_hi   = ci[2, ],
    mean_conc   = mean_conc,
    mean_lo     = mean_conc - sem,
    mean_hi     = mean_conc + sem,
    n           = n
  )
}

# One PDF per statistic: median with bootstrap CI, mean with SEM
CURVE_STATS <- list(
  median = list(cols = c("median_conc", "median_lo", "median_hi"), title = "Median fructose concentration (95% bootstrap CI)"),
  mean   = list(cols = c("mean_conc", "mean_lo", "mean_hi"),       title = "Mean fructose concentration (SEM band)")
)

plot_group_curves <- function(stat) {
  curves <- expand_grid(group = GROUP_LEVELS, visit = VISIT_LEVELS) %>%
    pmap_dfr(function(group, visit) {
      ac <- average_curve(group, visit)
      if (is.null(ac)) return(NULL)
      ac %>% mutate(group = group, visit = visit)
    })
  if (nrow(curves) == 0) return(NULL)
  curves <- curves %>% mutate(group = factor(group, levels = GROUP_LEVELS), visit = factor(visit, levels = VISIT_LEVELS))

  cols <- CURVE_STATS[[stat]]$cols
  ggplot(curves, aes(time_min, .data[[cols[1]]], color = paste(group, visit, sep = "_"), fill = paste(group, visit, sep = "_"))) +
    geom_ribbon(aes(ymin = .data[[cols[2]]], ymax = .data[[cols[3]]]), alpha = 0.2, color = NA) +
    geom_line(aes(linetype = visit), linewidth = 0.9) +
    facet_wrap(vars(group), nrow = 1, labeller = labeller(group = GROUP_LABELS)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    scale_color_manual(values = GROUP_VISIT_LINE_COLORS, guide = "none") +
    scale_fill_manual(values = GROUP_VISIT_LINE_COLORS, guide = "none") +
    scale_linetype_manual(values = VISIT_LINETYPES, labels = VISIT_LABELS, name = NULL) +
    guides(linetype = guide_legend(keywidth = unit(1.2, "cm"))) +
    labs(title = paste0(CURVE_STATS[[stat]]$title, ": baseline vs week 6"),
         x = "Time (min)", y = "Concentration (mg/L)") +
    theme_Publication()
}

for (stat in names(CURVE_STATS)) {
  p <- plot_group_curves(stat)
  if (!is.null(p)) {
    out_path <- file.path(OUT_DIR, sprintf("group_summary_curves_%s.pdf", stat))
    ggsave(out_path, p, width = 9, height = 5, dpi = 150)
    cat("\nSaved", out_path, "\n")
  }
}

# ---- Curve-derived PK metrics (AUC, Cmax, Tmax) per subject x visit -------
# Cmax and Tmax come from each subject's simulated fitted curve on FINE_T_GROUP.
curve_metrics <- expand_grid(group = GROUP_LEVELS, visit = VISIT_LEVELS) %>%
  pmap_dfr(function(group, visit) {
    m <- curve_matrix(group, visit, completed_only = FALSE)
    if (is.null(m)) return(NULL)
    f <- reliable_fits[match(paste(colnames(m), visit), paste(reliable_fits$subject_id, reliable_fits$visit)), ]
    # AUC to infinity: every structure delivers F * dose to the blood and kel clears it.
    tibble(
      subject_id = colnames(m), group = group, visit = visit, completed = f$completed,
      AUC  = f$F * f$dose_mg / (f$Vd * f$kel),
      Cmax = apply(m, 2, max),
      Tmax = FINE_T_GROUP[apply(m, 2, which.max)]
    )
  }) %>%
  mutate(group = factor(group, levels = GROUP_LEVELS), visit = factor(visit, levels = VISIT_LEVELS))
write_csv(curve_metrics, file.path(OUT_DIR, "group_curve_metrics.csv"))
metrics_completed <- curve_metrics %>% filter(completed)

curve_metrics_summary <- metrics_completed %>%
  pivot_longer(c(AUC, Cmax, Tmax), names_to = "metric", values_to = "value") %>%
  group_by(group, visit, metric) %>%
  summarise(n = n(), median = median(value), q25 = quantile(value, 0.25), q75 = quantile(value, 0.75), .groups = "drop") %>%
  arrange(metric, group, visit)
write_csv(curve_metrics_summary, file.path(OUT_DIR, "group_curve_metrics_summary.csv"))
cat("\n=== Curve-derived metrics: median (IQR) per group x visit ===\n")
print(as.data.frame(curve_metrics_summary), digits = 3)

# Paired Wilcoxon within each arm (>= 3 pairs): log scale for AUC and Cmax, minutes for Tmax
metric_deltas <- metrics_completed %>%
  pivot_longer(c(AUC, Cmax, Tmax), names_to = "metric", values_to = "value") %>%
  pivot_wider(names_from = visit, values_from = value) %>%
  filter(!is.na(baseline), !is.na(week6)) %>%
  mutate(delta = if_else(metric == "Tmax", week6 - baseline, log(week6 / baseline)))

metric_wilcoxon <- metric_deltas %>%
  group_by(metric, group) %>%
  summarise(n_paired = n(), median_delta = median(delta),
            p = if (n() >= 3) tryCatch(wilcox.test(delta, mu = 0, exact = if (first(metric) == "Tmax") FALSE else NULL)$p.value,
                                       error = function(e) NA_real_) else NA_real_,
            .groups = "drop") %>%
  mutate(label = case_when(is.na(p) ~ sprintf("n=%d", n_paired),
                           p < 0.001 ~ sprintf("p<0.001 (n=%d)", n_paired),
                           TRUE ~ sprintf("p=%.3f (n=%d)", p, n_paired)))
write_csv(metric_wilcoxon, file.path(OUT_DIR, "group_curve_metrics_wilcoxon.csv"))
cat("\n=== Paired Wilcoxon, week 6 vs baseline within each arm (curve-derived metrics) ===\n")
print(as.data.frame(metric_wilcoxon %>% select(-label)), digits = 3)

# Same mixed model for the curve metrics (log scale for AUC and Cmax, minutes for Tmax).
metric_mixed <- metrics_completed %>%
  pivot_longer(c(AUC, Cmax, Tmax), names_to = "metric", values_to = "value") %>%
  group_by(metric) %>% group_modify(~ mixed_visit_tests(.x, log_scale = .y$metric != "Tmax")) %>% ungroup()
metric_tests <- metric_wilcoxon %>% select(-label) %>% rename(p_wilcoxon = p) %>%
  mutate(group = as.character(group)) %>%
  left_join(metric_mixed %>% select(-n_subjects), by = c("metric", "group")) %>%
  mutate(label = test_label(n_paired, p_wilcoxon, p_lmm), group = factor(group, levels = GROUP_LEVELS))
write_csv(metric_tests, file.path(OUT_DIR, "group_curve_metrics_tests.csv"))
cat("\n=== Wilcoxon and LMM side by side (curve-derived metrics) ===\n")
print(as.data.frame(metric_tests %>% select(-label)), digits = 3)

METRIC_LABELS <- c(AUC = "AUC (mg*min/L)", Cmax = "Cmax (mg/L)", Tmax = "Tmax (min)")

for (metric in names(METRIC_LABELS)) {
  ann <- metric_tests %>% filter(metric == !!metric)
  p <- ggplot(metrics_completed, aes(visit, .data[[metric]], fill = paste(group, visit, sep = "_"))) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_line(aes(group = subject_id), color = "grey60", linewidth = 0.3, alpha = 0.7) +
    geom_point(size = 1.2, alpha = 0.6, color = "black") +
    geom_text(data = ann, aes(x = 1.5, y = Inf, label = label), vjust = 1.4, size = 2.8, inherit.aes = FALSE) +
    facet_wrap(vars(group), nrow = 1, scales = "free_y", labeller = labeller(group = GROUP_LABELS)) +
    scale_x_discrete(labels = VISIT_LABELS) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    scale_fill_manual(values = GROUP_VISIT_COLORS, guide = "none") +
    labs(subtitle = interaction_subtitle(ann), title = metric, x = NULL, y = METRIC_LABELS[[metric]]) +
    theme_Publication()
  out_path <- file.path(OUT_DIR, sprintf("group_curve_%s_boxplot.pdf", tolower(metric)))
  ggsave(out_path, p, width = 7, height = 5, dpi = 150)
  cat("\nSaved", out_path, "\n")
}

cat("\nSaved", file.path(OUT_DIR, "group_parameter_summary.csv"), "\n")
