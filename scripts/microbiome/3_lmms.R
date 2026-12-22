# =============================================================================
# 3_lmms.R - linear mixed models for the change over weeks 0-6 in the participants
#
# Model per outcome: y ~ arm * week + (1 | subject), week as a factor (0-6), Autologous as the
# reference arm, fitted with lmerTest (REML, Satterthwaite df). Uses the observed data of all
# 24 participants: the model handles the missing weeks, so nothing is imputed.
#   - type III ANOVA: arm, week and arm x week (the interaction asks whether the arms changed
#     differently over time)
#   - within-arm change from week 0 at each week (emmeans, FDR across weeks)
#   - difference in differences per week: (Donor - Autologous) change from week 0, FDR across
#     weeks
# Outcomes: richness, Shannon, log10 D. piger and log10 Desulfovibrio genus total.
# D. fairfieldensis is left out: it is detected in a single participant.
# A per-species screen fits the same model to every species passing the prevalence filter set in
# 1_datacleaning.R and BH-adjusts the arm x week p-values across species.
#
# Input : data/processed/microbiome/ (1_datacleaning.R)
# Output: results/microbiome/lmm/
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
out_dir <- "results/microbiome/lmm"
arm_levels <- c("Autologous", "Donor")   # Autologous is the reference arm
desulfo_vars <- c("Desulfovibrio_piger", "Desulfovibrio_fairfieldensis", "Desulfovibrio_total")
# Arm colours as in scripts/fructose_modelling/03_group_summary_shared_kel.R; donors from the
# same ColorBrewer Dark2 palette
group_colors <- c("Stool donor" = "#7570b3", Autologous = "#1b9e77", Donor = "#d95f02")
group_labels <- c("Stool donor" = "Donors", Autologous = "Autologous FMT", Donor = "Donor FMT")
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
# Pseudocount for log10 of the Desulfovibrio outcomes, which come from the unfloored profiles
# and so have no fixed detection limit: half the smallest non-zero value, taken from `ref` (all
# participant-weeks and donors) so a taxon keeps the same pseudocount whichever subset is
# plotted or modelled. The species screen uses SPECIES_PC instead.
half_min_pseudocount <- function(x) min(x[x > 0]) / 2
log10_pc <- function(x, ref = x) log10(x + half_min_pseudocount(ref))
pretty_species <- function(x) str_replace_all(x, "_", " ")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
emm_options(lmer.df = "satterthwaite")

meta <- read_csv("data/processed/microbiome/ffit_mb_meta.csv", show_col_types = FALSE)
abund <- readRDS("data/processed/microbiome/ffit_mb_abundance.RDS")   # %, rows match meta
stopifnot(identical(rownames(abund), meta$sample_key))
WEEKS <- 0:6

# ---- Data -------------------------------------------------------------------------------
# Flagged samples (1_datacleaning.R) are dropped; the participant's other weeks stay, since the
# model does not need a complete series.
part <- meta %>% filter(role == "participant", !excluded_longitudinal) %>%
  mutate(arm = factor(arm, levels = arm_levels),
         week_f = factor(week, levels = WEEKS),
         subject = factor(subject))
# log10 with the per-taxon half-min pseudocount from all participant-weeks and donors (script 2
# does the same), on the unfloored abundances that 1_datacleaning.R writes for Desulfovibrio
for (v in desulfo_vars) part[[paste0(v, "_log10")]] <- log10_pc(part[[v]], meta[[v]])
donors <- meta %>% filter(role == "donor")
for (v in desulfo_vars) donors[[paste0(v, "_log10")]] <- log10_pc(donors[[v]], meta[[v]])

OUTCOMES <- c(richness = "Species richness", shannon = "Shannon index",
              Desulfovibrio_piger_log10 = "log10 D. piger (%)",
              Desulfovibrio_total_log10 = "log10 Desulfovibrio total (%)")

# ---- Model helpers ----------------------------------------------------------------------------
fit_lmm <- function(d, y) {
  lmerTest::lmer(as.formula(paste(y, "~ arm * week_f + (1 | subject)")), data = d, REML = TRUE)
}

sig_stars <- function(q) case_when(q < 0.001 ~ "***", q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ "")

lmm_results <- function(fit, y) {
  aov <- as.data.frame(anova(fit, type = 3)) %>% rownames_to_column("term") %>%
    transmute(outcome = y, term, F = `F value`, df_num = NumDF, df_den = DenDF, p = `Pr(>F)`)
  emm <- emmeans(fit, ~ arm * week_f)
  within <- contrast(emmeans(fit, ~ week_f | arm), "trt.vs.ctrl", adjust = "fdr") %>%
    as.data.frame() %>%
    transmute(outcome = y, arm, contrast, estimate, SE, df, p_fdr = p.value)
  did <- contrast(emm, interaction = c("revpairwise", "trt.vs.ctrl"), adjust = "fdr") %>%
    as.data.frame() %>%
    transmute(outcome = y, contrast = paste(arm_revpairwise, "|", week_f_trt.vs.ctrl),
              week = as.integer(str_extract(week_f_trt.vs.ctrl, "^[0-9]+")),
              estimate, SE, df, p_fdr = p.value, stars = sig_stars(p.value))
  list(anova = aov, within = within, did = did, singular = isSingular(fit))
}

# ---- Primary outcomes ---------------------------------------------------------------------------
res <- imap(OUTCOMES, function(lab, y) lmm_results(fit_lmm(part, y), y))
anova_tab  <- map_dfr(res, "anova") %>% as_tibble()
within_tab <- map_dfr(res, "within")
did_tab    <- map_dfr(res, "did")

write_csv(anova_tab, file.path(out_dir, "lmm_anova.csv"))
write_csv(within_tab, file.path(out_dir, "lmm_change_from_baseline_per_arm.csv"))
write_csv(did_tab, file.path(out_dir, "lmm_difference_in_differences.csv"))

cat("Type III ANOVA (Satterthwaite):\n")
print(anova_tab %>% mutate(across(c(F, df_den, p), ~ signif(.x, 3))), n = Inf)
cat("\nSingular fits:", paste(names(res)[map_lgl(res, "singular")], collapse = ", "), "\n")

# ---- Line plots ------------------------------------------------------------------------------------
plot_lmm <- function(y, lab) {
  msd <- part %>% group_by(arm, week) %>%
    summarise(mean = mean(.data[[y]]), se = sd(.data[[y]]) / sqrt(n()), .groups = "drop")
  p_int <- anova_tab$p[anova_tab$outcome == y & anova_tab$term == "arm:week_f"]
  ytop <- max(part[[y]], na.rm = TRUE)
  stars <- did_tab %>% filter(outcome == y, stars != "") %>% mutate(ypos = ytop * 1.03)
  ggplot(msd, aes(week, mean, colour = arm, group = arm)) +
    geom_hline(yintercept = mean(donors[[y]]), colour = group_colors[["Stool donor"]],
               linetype = "dashed", linewidth = 0.4) +
    geom_jitter(data = part, aes(y = .data[[y]]), width = 0.12, height = 0, size = 0.9, alpha = 0.5) +
    geom_line(linewidth = 0.8) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
    geom_point(size = 1.8) +
    geom_text(data = stars, aes(x = week, y = ypos, label = stars), inherit.aes = FALSE, size = 5) +
    scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
    scale_x_continuous(breaks = WEEKS) +
    labs(title = lab, subtitle = sprintf("LMM arm x week: p = %s", fmt_p(p_int)),
         x = "Week", y = lab) +
    theme_Publication()
}
lmm_plots <- imap(OUTCOMES, ~ plot_lmm(.y, .x))
ggsave(file.path(out_dir, "lmm_lineplots.pdf"), ggarrange(plotlist = lmm_plots, ncol = 2, nrow = 2,
       common.legend = TRUE, legend = "bottom"), width = 12, height = 10, device = cairo_pdf)

# ---- Desulfovibrio detection over time (descriptive) ------------------------------------------------
prev_time <- part %>% group_by(arm, week) %>%
  summarise(n = n(), n_present = sum(Desulfovibrio_piger_present), .groups = "drop") %>%
  mutate(pct = 100 * n_present / n)
write_csv(prev_time, file.path(out_dir, "dpiger_detection_over_time.csv"))
prev_plot <- ggplot(prev_time, aes(week, pct, colour = arm)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  geom_text(aes(label = paste0(n_present, "/", n)), vjust = -0.8, size = 2.8, show.legend = FALSE) +
  scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_x_continuous(breaks = WEEKS) + scale_y_continuous(limits = c(0, 105)) +
  labs(title = "D. piger detection over time", x = "Week", y = "Detected (% of participants)") +
  theme_Publication() + theme(plot.title = element_text(face = "bold.italic"))
ggsave(file.path(out_dir, "dpiger_detection_over_time.pdf"), prev_plot, width = 6, height = 5)

# ---- Per-species screen ----------------------------------------------------------------------------
ab <- abund[as.character(part$sample_key), , drop = FALSE]
# The species set is chosen in 1_datacleaning.R, on the participants' baseline samples only.
species_filter <- read_csv("data/processed/microbiome/ffit_mb_species_filter.csv", show_col_types = FALSE)
species <- species_filter$species[species_filter$keep]
stopifnot(all(species %in% colnames(ab)))
# One pseudocount for the whole screen rather than a half-min per species: the floored table has
# a single detection limit, so half of the smallest value it can show is the natural choice, and
# it keeps the log abundances comparable between species instead of shifting each one by its own
# rarest observation.
SPECIES_PC <- min(abund[abund > 0]) / 2
cat(sprintf("Pseudocount for the species screen: %.4g%% (half the smallest non-zero value)\n",
            SPECIES_PC))
cat(sprintf("\nSpecies screen: %d of %d species (see ffit_mb_species_filter.csv)\n",
            length(species), nrow(species_filter)))

# Week is a factor here as well, so the shape of the change over time is free. Each species
# gets the arm x week omnibus test (6 df, any pattern) and, separately, the difference in
# differences at every week against that species' own baseline, FDR-adjusted across the six
# weeks. A species whose arms part early and close again would be missed by the omnibus test
# but shows up in the per-week contrasts.
screen_raw <- map_dfr(species, function(s) {
  d <- part %>% select(subject, arm, week_f) %>% mutate(y = log10(ab[, s] + SPECIES_PC))
  fit <- tryCatch(suppressMessages(suppressWarnings(fit_lmm(d, "y"))), error = function(e) NULL)
  if (is.null(fit)) return(tibble(species = s, week = NA_integer_, p_interaction = NA_real_))
  aov <- anova(fit, type = 3)
  ct <- contrast(emmeans(fit, ~ arm * week_f), interaction = c("revpairwise", "trt.vs.ctrl"),
                 adjust = "fdr") %>% as.data.frame()
  tibble(species = s,
         week = as.integer(str_extract(ct$week_f_trt.vs.ctrl, "^[0-9]+")),
         did = ct$estimate, p_did_fdr = ct$p.value,
         F_interaction = aov["arm:week_f", "F value"],
         p_interaction = aov["arm:week_f", "Pr(>F)"],
         singular = isSingular(fit))
})

screen <- screen_raw %>%
  distinct(species, F_interaction, p_interaction, singular) %>%
  left_join(screen_raw %>% group_by(species) %>%
              summarise(min_q_week = min(p_did_fdr), week_of_min = week[which.min(p_did_fdr)],
                        n_weeks_sig = sum(p_did_fdr < 0.05), .groups = "drop"), by = "species") %>%
  mutate(q_interaction = p.adjust(p_interaction, "BH")) %>%
  arrange(p_interaction)
# p_did_fdr is adjusted over the six weeks of one species. q_did_global adds BH over every
# species x week test at once, which is the honest number when the screen is read as a whole:
# a species picked out by p_did_fdr alone is a candidate, not a finding.
did_species <- screen_raw %>% select(species, week, did, p_did_fdr) %>%
  mutate(q_did_global = p.adjust(p_did_fdr, "BH"), stars = sig_stars(p_did_fdr)) %>%
  arrange(species, week)
write_csv(screen, file.path(out_dir, "lmm_species_screen.csv"))
write_csv(did_species, file.path(out_dir, "lmm_species_did_per_week.csv"))

cat("Top species by arm x week p-value:\n")
print(screen %>% head(10) %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), width = Inf)
cat(sprintf("Species with omnibus q < 0.1: %d\n", sum(screen$q_interaction < 0.1, na.rm = TRUE)))
cat(sprintf("Species with at least one week at FDR q < 0.05 within that species: %d\n",
            sum(screen$n_weeks_sig > 0, na.rm = TRUE)))
cat(sprintf("Species-week tests surviving BH across the whole screen: %d of %d\n",
            sum(did_species$q_did_global < 0.05, na.rm = TRUE), nrow(did_species)))
cat("\nWeeks at which the arms differ most often (per-week FDR q < 0.05):\n")
print(did_species %>% filter(p_did_fdr < 0.05) %>% count(week, name = "n_species"))

# Line plots of the 10 species with the smallest omnibus p-values. The p-values sit inside the
# panels, not in the facet strip: the omnibus p at the bottom, and a star at each week whose
# difference in differences passes FDR within that species.
top_sp <- head(screen$species, 20)
lg <- map(top_sp, ~ log10(abund[, .x] + SPECIES_PC)) %>% set_names(top_sp) %>% as_tibble() %>%
  mutate(sample_key = meta$sample_key)
pdat <- part %>% select(sample_key, arm, week) %>% left_join(lg, by = "sample_key") %>%
  pivot_longer(all_of(top_sp), names_to = "species", values_to = "value") %>%
  mutate(species = factor(species, levels = top_sp))
msd <- pdat %>% group_by(arm, week, species) %>%
  summarise(mean = mean(value), se = sd(value) / sqrt(n()), .groups = "drop")
facet_lab <- setNames(pretty_species(top_sp), top_sp)
panel_top <- pdat %>% group_by(species) %>% summarise(ytop = max(value, na.rm = TRUE), .groups = "drop")
star_dat <- did_species %>% filter(species %in% top_sp, p_did_fdr < 0.05) %>%
  mutate(species = factor(species, levels = top_sp)) %>% left_join(panel_top, by = "species")
omni_dat <- screen %>% filter(species %in% top_sp) %>%
  mutate(species = factor(species, levels = top_sp),
         label = sprintf("arm x week p = %s", fmt_p(p_interaction)))

top_plot <- ggplot(msd, aes(week, mean, colour = arm, group = arm)) +
  geom_jitter(data = pdat, aes(y = value), width = 0.12, height = 0, size = 0.8, alpha = 0.5) +
  geom_line(linewidth = 0.8) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  geom_point(size = 1.5) +
  geom_text(data = star_dat, aes(x = week, y = ytop, label = stars), inherit.aes = FALSE,
            size = 4, vjust = -0.1) +
  geom_text(data = omni_dat, aes(x = -Inf, y = -Inf, label = label), inherit.aes = FALSE,
            hjust = -0.06, vjust = -0.8, size = 2.4) +
  scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_x_continuous(breaks = WEEKS) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
  facet_wrap(~ species, scales = "free_y", nrow = 4, labeller = as_labeller(facet_lab)) +
  labs(title = "Species with the smallest LMM arm x week p-values", x = "Week",
       y = "log10(relative abundance, %)") +
  theme_Publication() + theme(strip.text = element_text(size = 8, face = "bold.italic"))
ggsave(file.path(out_dir, "lmm_species_top10_lineplots.pdf"), top_plot, width = 16, height = 8, device = cairo_pdf)

cat("\nWritten to", out_dir, "\n")
