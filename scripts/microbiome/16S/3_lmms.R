# =============================================================================
# 16S/3_lmms.R - linear mixed models for the change from week 0 to week 6, duodenal biopsies
#
# The 16S counterpart of ../3_lmms.R, with the same model: y ~ arm * week_f + (1 | subject),
# Autologous as the reference arm, lmerTest (REML, Satterthwaite df). With biopsies at week 0
# and week 6 only, the per-week model of the stool analysis is a single model, and its arm x
# week term is the difference in differences at week 6: how much more the Donor arm moved from
# its own baseline than the Autologous arm did. The model keeps FF004 and FF007, who have a
# baseline biopsy only; they inform the baseline means and the subject variance.
#   - difference in differences at week 6
#   - within-arm change from week 0, from the same model
# Outcomes: ASV richness and Shannon (rarefied, 16S/1_datacleaning.R). The same models on
# diversity rarefied to 10,000 reads go to lmm_sensitivity_depth10k.csv. Desulfovibrio, an
# outcome of the stool analysis, is not detected in any biopsy.
# Per-taxon screens fit the same model to log10 abundance of every genus, and separately every
# ASV, passing the prevalence filter set in 16S/1_datacleaning.R, BH-adjusting across the taxa
# of each screen. Genus is the main screen; the ASV screen checks for changes confined to one
# sequence variant (see run_screen below).
#
# Input : data/processed/microbiome/16S/ (16S/1_datacleaning.R)
# Output: results/microbiome/16S/lmm/
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(ggthemes)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})
source("scripts/assets/theme_publication.R")
source("scripts/assets/palettes.R")
in_dir  <- "data/processed/microbiome/16S"
out_dir <- "results/microbiome/16S/lmm"
arm_levels <- c("Autologous", "Donor")   # Autologous is the reference arm
group_colors <- GROUP_COLORS
group_labels <- c(Autologous = "Autologous FMT", Donor = "Donor FMT")
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
sig_stars <- function(q) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
emm_options(lmer.df = "satterthwaite")

meta <- read_csv(file.path(in_dir, "ffit_16s_meta.csv"), show_col_types = FALSE)
WEEKS <- c(0, 6)

part <- meta %>%
  mutate(arm = factor(arm, levels = arm_levels),
         week_f = factor(week, levels = WEEKS),
         subject = factor(subject))

OUTCOMES <- c(richness = "ASV richness", shannon = "Shannon index")
OUTCOMES_SENS <- c(richness_10k = "ASV richness, 10,000 reads",
                   shannon_10k = "Shannon index, 10,000 reads")

# ---- Model --------------------------------------------------------------------------------
fit_lmm <- function(d, y) {
  d <- d %>% filter(!is.na(.data[[y]]))
  if (n_distinct(d$week_f) < 2 || n_distinct(d$arm) < 2) return(NULL)
  tryCatch(suppressMessages(suppressWarnings(
    lmerTest::lmer(as.formula(paste(y, "~ arm * week_f + (1 | subject)")), data = d, REML = TRUE))),
    error = function(e) NULL)
}

#' Difference in differences at week 6 and the within-arm changes, from one model
lmm_results <- function(d, y, label = y) {
  fit <- fit_lmm(d, y)
  na_did <- tibble(outcome = label, estimate = NA_real_, SE = NA_real_, df = NA_real_,
                   p = NA_real_, singular = NA)
  if (is.null(fit)) return(list(did = na_did, within = tibble()))
  co <- summary(fit)$coefficients
  i <- grep("^armDonor:week_f", rownames(co))
  did <- if (length(i) != 1) na_did %>% mutate(singular = isSingular(fit)) else
    tibble(outcome = label, estimate = co[i, "Estimate"], SE = co[i, "Std. Error"],
           df = co[i, "df"], p = co[i, "Pr(>|t|)"], singular = isSingular(fit))
  within <- contrast(emmeans(fit, ~ week_f | arm), "trt.vs.ctrl") %>% as.data.frame() %>%
    transmute(outcome = label, arm, contrast, estimate, SE, df, p = p.value)
  n <- d %>% filter(!is.na(.data[[y]])) %>% summarise(n_biopsies = n(), n_subjects = n_distinct(subject))
  list(did = bind_cols(did, n), within = within)
}

# ---- Alpha diversity ----------------------------------------------------------------------------
res <- imap(OUTCOMES, function(lab, y) lmm_results(part, y))
did_tab <- map_dfr(res, "did") %>% mutate(stars = sig_stars(p))
within_tab <- map_dfr(res, "within") %>% as_tibble()
res_sens <- imap(OUTCOMES_SENS, function(lab, y) lmm_results(part, y))
sens_tab <- as_tibble(bind_rows(map_dfr(res_sens, "did") %>% mutate(term = "difference in differences"),
                      map_dfr(res_sens, "within") %>% mutate(term = paste("within", arm)) %>%
                        select(-arm, -contrast)))

write_csv(did_tab, file.path(out_dir, "lmm_difference_in_differences.csv"))
write_csv(within_tab, file.path(out_dir, "lmm_change_from_baseline_per_arm.csv"))
write_csv(sens_tab, file.path(out_dir, "lmm_sensitivity_depth10k.csv"))

cat("Difference in differences at week 6 (Donor - Autologous change from week 0):\n")
print(did_tab %>% mutate(across(c(estimate, SE, df, p), ~ signif(.x, 3))), width = Inf)
cat("\nWithin-arm change from week 0:\n")
print(within_tab %>% mutate(across(c(estimate, SE, df, p), ~ signif(.x, 3))), width = Inf)
cat("\nSensitivity, diversity rarefied to 10,000 reads (biopsies below that depth dropped):\n")
print(sens_tab %>% select(outcome, term, estimate, SE, p, n_biopsies) %>%
        mutate(across(c(estimate, SE, p), ~ signif(.x, 3))), width = Inf)

# ---- Line plots ------------------------------------------------------------------------------------
plot_lmm <- function(y, lab) {
  msd <- part %>% group_by(arm, week) %>%
    summarise(mean = mean(.data[[y]]), se = sd(.data[[y]]) / sqrt(n()), .groups = "drop")
  dd <- did_tab %>% filter(outcome == y)
  rng <- range(part[[y]], na.rm = TRUE)
  ggplot(msd, aes(week, mean, colour = arm, group = arm)) +
    geom_line(data = part, aes(y = .data[[y]], group = subject), linewidth = 0.25, alpha = 0.35) +
    geom_jitter(data = part, aes(y = .data[[y]]), width = 0.15, height = 0, size = 0.9, alpha = 0.5) +
    geom_line(linewidth = 0.9) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3) +
    geom_point(size = 2) +
    annotate("text", x = 3, y = rng[2] + 0.06 * diff(rng), size = 2.8,
             label = sprintf("difference in differences: p = %s", fmt_p(dd$p))) +
    scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
    scale_x_continuous(breaks = WEEKS, expand = expansion(add = 0.6)) +
    labs(title = lab, x = "Week", y = lab) +
    theme_Publication()
}
lmm_plots <- imap(OUTCOMES, ~ plot_lmm(.y, .x))
ggsave(file.path(out_dir, "lmm_lineplots.pdf"), ggarrange(plotlist = lmm_plots, ncol = 2,
       common.legend = TRUE, legend = "bottom"), width = 10, height = 5.5, device = cairo_pdf)

# ---- Per-taxon screens: genus and ASV -------------------------------------------------------------
#' Fit the week 6 difference in differences to log10 abundance of every taxon that passes the
#' prevalence filter, BH across taxa, and plot the top 20. One pseudocount per screen, as for
#' the stool species: the floored table has a single detection limit, and half of the smallest
#' value it shows is the natural choice.
run_screen <- function(level, ab_file, filter_file, title_taxa) {
  ab_all <- readRDS(file.path(in_dir, ab_file))   # %, floored, rows match meta
  stopifnot(identical(rownames(ab_all), meta$sample_key))
  filt <- read_csv(file.path(in_dir, filter_file), show_col_types = FALSE)
  taxa <- filt$taxon[filt$keep]
  stopifnot(all(taxa %in% colnames(ab_all)))
  pc <- min(ab_all[ab_all > 0]) / 2
  cat(sprintf("\n%s screen: %d of %d taxa; pseudocount %.4g%%\n", level, length(taxa), nrow(filt), pc))

  ab <- ab_all[as.character(part$sample_key), , drop = FALSE]
  screen <- map_dfr(taxa, function(tx) {
    d <- part %>% select(subject, arm, week_f) %>% mutate(y = log10(ab[, tx] + pc))
    lmm_results(d, "y", label = tx)$did
  }) %>%
    rename(taxon = outcome, did = estimate) %>%
    mutate(q_BH = p.adjust(p, "BH"), stars = sig_stars(q_BH)) %>%
    left_join(filt %>% select(-keep), by = "taxon") %>%
    relocate(label, .after = taxon) %>%
    arrange(p)
  write_csv(screen, file.path(out_dir, sprintf("lmm_%s_screen.csv", tolower(level))))

  cat(sprintf("Top %s by the week 6 difference in differences:\n", title_taxa))
  print(screen %>% head(10) %>% select(label, did, SE, p, q_BH, prevalence_baseline, singular) %>%
          mutate(across(where(is.double), ~ signif(.x, 3))), width = Inf)
  cat(sprintf("BH q < 0.05: %d; q < 0.1: %d; unadjusted p < 0.05: %d of %d (%.1f expected by chance); singular fits: %d\n",
              sum(screen$q_BH < 0.05, na.rm = TRUE), sum(screen$q_BH < 0.1, na.rm = TRUE),
              sum(screen$p < 0.05, na.rm = TRUE), nrow(screen), 0.05 * sum(!is.na(screen$p)),
              sum(screen$singular, na.rm = TRUE)))

  # Line plots of the 20 taxa ranked highest; p and q of the difference in differences inside
  # each panel
  top <- head(screen$taxon, 20)
  labs_top <- setNames(screen$label[match(top, screen$taxon)], top)
  pdat <- map_dfr(top, ~ tibble(sample_key = meta$sample_key, taxon = .x,
                                value = log10(ab_all[, .x] + pc))) %>%
    inner_join(part %>% select(sample_key, subject, arm, week), by = "sample_key") %>%
    mutate(taxon = factor(taxon, levels = top))
  msd <- pdat %>% group_by(arm, week, taxon) %>%
    summarise(mean = mean(value), se = sd(value) / sqrt(n()), .groups = "drop")
  lab_dat <- screen %>% filter(taxon %in% top) %>%
    mutate(taxon = factor(taxon, levels = top),
           label = sprintf("p = %s | q = %s", fmt_p(p), fmt_p(q_BH)))
  top_plot <- ggplot(msd, aes(week, mean, colour = arm, group = arm)) +
    geom_jitter(data = pdat, aes(y = value), width = 0.2, height = 0, size = 0.8, alpha = 0.5) +
    geom_line(linewidth = 0.8) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.3) +
    geom_point(size = 1.5) +
    geom_text(data = lab_dat, aes(x = -Inf, y = -Inf, label = label), inherit.aes = FALSE,
              hjust = -0.06, vjust = -0.8, size = 2.4) +
    scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
    scale_x_continuous(breaks = WEEKS, expand = expansion(add = 0.8)) +
    scale_y_continuous(expand = expansion(mult = c(0.15, 0.1))) +
    facet_wrap(~ taxon, scales = "free_y", nrow = 4, labeller = as_labeller(labs_top)) +
    labs(title = sprintf("%s ranked by the Donor - Autologous change from baseline at week 6",
                         if (level == "ASV") "ASVs" else "Genera"),
         x = "Week", y = "log10(relative abundance, %)") +
    theme_Publication() + theme(strip.text = element_text(size = 7, face = "bold.italic"))
  ggsave(file.path(out_dir, sprintf("lmm_%s_top20_lineplots.pdf", tolower(level))), top_plot,
         width = 14, height = 14, device = cairo_pdf)
  screen
}

# Genus is the main screen: it is the level the 16S taxonomy assigns reliably, and pooling the
# ASVs of a genus makes the sparse duodenal counts less zero-heavy. The ASV screen asks whether
# a change is confined to one sequence variant that the genus total would dilute; it carries a
# heavier multiple-testing burden (about three times as many tests), and ASVs of one genus are
# correlated, so BH is if anything conservative there.
genus_screen <- run_screen("Genus", "ffit_16s_genus.RDS", "ffit_16s_genus_filter.csv", "genera")
asv_screen   <- run_screen("ASV", "ffit_16s_asv.RDS", "ffit_16s_asv_filter.csv", "ASVs")

# Do the top ASVs point to the same genera as the genus screen?
cat("\nGenus of the ASVs with unadjusted p < 0.05, and that genus's own result:\n")
print(asv_screen %>% filter(p < 0.05) %>%
        left_join(genus_screen %>% select(taxon, p_genus = p, did_genus = did), by = c(genus = "taxon")) %>%
        select(label, did, p, q_BH, did_genus, p_genus) %>%
        mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf, width = Inf)

cat("\nWritten to", out_dir, "\n")
