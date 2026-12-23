# =============================================================================
# 3_lmms.R - linear mixed models for the change over weeks 0-6 in the participants
#
# Model per outcome: y ~ arm * week + (1 | subject), week as a factor (0-6), Autologous as the
# reference arm, fitted with lmerTest (REML, Satterthwaite df). Uses the observed data of all
# 24 participants: the model handles the missing weeks, so nothing is imputed.
# Inference is per week, not from one all-weeks model. For every post-FMT week w the script
# fits y ~ arm * week_f + (1 | subject) on weeks 0 and w only, so the arm x week term is the
# difference in differences at that week. Fitting each week separately keeps the shape of the
# change over time free and stops a quiet week borrowing strength from the others.
#   - difference in differences per week: (Donor - Autologous) change from week 0, FDR across
#     the six weeks within an outcome
#   - within-arm change from week 0 at each week, from the same per-week models
# The all-weeks model (arm * week_f over weeks 0-6) is still fitted and its type III ANOVA is
# written to lmm_anova.csv for reference, but no figure or species ranking uses it: its 6 df
# interaction has little power against a change confined to one or two weeks.
# Outcomes: richness, Shannon, log10 D. piger and log10 Desulfovibrio genus total.
# D. fairfieldensis is left out: it is detected in a single participant.
# A per-species screen fits the same per-week models to every species passing the prevalence
# filter set in 1_datacleaning.R, BH-adjusting across species within each week. Species are
# ranked for plotting by their best result at week 1 or week 2, where an FMT effect is expected.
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
source("scripts/assets/palettes.R")
out_dir <- "results/microbiome/lmm"
arm_levels <- c("Autologous", "Donor")   # Autologous is the reference arm
desulfo_vars <- c("Desulfovibrio_piger", "Desulfovibrio_fairfieldensis", "Desulfovibrio_total")
group_colors <- GROUP_COLORS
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

# ---- Per-week models against baseline ---------------------------------------------------------
#' Fit one model on week 0 and week `w` only. The arm x week coefficient is the difference in
#' differences at week w: how much more the Donor arm moved from its own baseline than the
#' Autologous arm did. Returns NULL when the subset cannot support the model.
fit_week <- function(d, y, w) {
  dw <- d %>% filter(week %in% c(0, w)) %>%
    mutate(week_f = factor(week, levels = c(0, w)), subject = factor(subject))
  if (n_distinct(dw$week_f) < 2 || n_distinct(dw$arm) < 2) return(NULL)
  tryCatch(suppressMessages(suppressWarnings(
    lmerTest::lmer(as.formula(paste(y, "~ arm * week_f + (1 | subject)")), data = dw, REML = TRUE))),
    error = function(e) NULL)
}

#' Difference in differences at every post-FMT week, each from its own model.
#' p_fdr is adjusted over the six weeks of one outcome.
perweek_did <- function(d, y, label = y, weeks = 1:6) {
  map_dfr(weeks, function(w) {
    fit <- fit_week(d, y, w)
    if (is.null(fit)) {
      return(tibble(outcome = label, week = w, estimate = NA_real_, SE = NA_real_,
                    df = NA_real_, p = NA_real_, singular = NA))
    }
    co <- summary(fit)$coefficients
    i <- grep("^armDonor:week_f", rownames(co))
    if (length(i) != 1) {
      return(tibble(outcome = label, week = w, estimate = NA_real_, SE = NA_real_,
                    df = NA_real_, p = NA_real_, singular = isSingular(fit)))
    }
    tibble(outcome = label, week = w, estimate = co[i, "Estimate"], SE = co[i, "Std. Error"],
           df = co[i, "df"], p = co[i, "Pr(>|t|)"], singular = isSingular(fit))
  }) %>% mutate(p_fdr = p.adjust(p, "fdr"), stars = sig_stars(p_fdr))
}

#' Within-arm change from week 0 at every post-FMT week, from the same per-week models.
perweek_within <- function(d, y, label = y, weeks = 1:6) {
  map_dfr(weeks, function(w) {
    fit <- fit_week(d, y, w)
    if (is.null(fit)) return(tibble())
    contrast(emmeans(fit, ~ week_f | arm), "trt.vs.ctrl") %>% as.data.frame() %>%
      transmute(outcome = label, arm, week = w, estimate, SE, df, p = p.value)
  }) %>% group_by(arm) %>% mutate(p_fdr = p.adjust(p, "fdr")) %>% ungroup()
}

# ---- Primary outcomes ---------------------------------------------------------------------------
# Per-week models drive every figure and the species ranking.
did_tab    <- imap_dfr(OUTCOMES, function(lab, y) perweek_did(part, y))
within_tab <- imap_dfr(OUTCOMES, function(lab, y) perweek_within(part, y))

# The all-weeks model is kept for reference only: its ANOVA goes to lmm_anova.csv and nothing
# downstream reads it.
res <- imap(OUTCOMES, function(lab, y) lmm_results(fit_lmm(part, y), y))
anova_tab <- map_dfr(res, "anova") %>% as_tibble()

write_csv(anova_tab, file.path(out_dir, "lmm_anova.csv"))
write_csv(within_tab, file.path(out_dir, "lmm_change_from_baseline_per_arm.csv"))
write_csv(did_tab, file.path(out_dir, "lmm_difference_in_differences.csv"))

cat("Difference in differences per week (Donor - Autologous change from week 0),\n")
cat("each week from its own model on weeks 0 and w:\n")
print(did_tab %>% mutate(across(c(estimate, SE, df, p, p_fdr), ~ signif(.x, 3))), n = Inf)
cat("\nSingular per-week fits:", sum(did_tab$singular, na.rm = TRUE), "of", nrow(did_tab), "\n")
cat("\nAll-weeks type III ANOVA (reference only, not used downstream):\n")
print(anova_tab %>% mutate(across(c(F, df_den, p), ~ signif(.x, 3))), n = Inf)

# ---- Line plots ------------------------------------------------------------------------------------
plot_lmm <- function(y, lab) {
  msd <- part %>% group_by(arm, week) %>%
    summarise(mean = mean(.data[[y]]), se = sd(.data[[y]]) / sqrt(n()), .groups = "drop")
  dd <- did_tab %>% filter(outcome == y)
  ytop <- max(part[[y]], na.rm = TRUE)
  stars <- dd %>% filter(stars != "") %>% mutate(ypos = ytop * 1.03)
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
    # No subtitle: the per-week p-values are in lmm_difference_in_differences.csv, and the
    # stars already mark the weeks that pass FDR.
    labs(title = lab, x = "Week", y = lab) +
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

# One model per species per post-FMT week, each against that species' own baseline. Weeks 1 and
# 2 decide the ranking: that is where an FMT effect is expected, and a species whose arms part
# early and close again would be buried by a test spread over all six weeks.
screen_raw <- map_dfr(species, function(sp) {
  d <- part %>% select(subject, arm, week) %>% mutate(y = log10(ab[, sp] + SPECIES_PC))
  perweek_did(d, "y", label = sp) %>% rename(species = outcome)
})

# BH across species within a week: the screen is read week by week, so each week is its own
# family of tests. p_fdr stays the within-species adjustment over the six weeks, and drives the
# stars on the panels.
screen_raw <- screen_raw %>% group_by(week) %>%
  mutate(q_week = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(stars = sig_stars(p_fdr))

EARLY <- c(1, 2)
early_rank <- screen_raw %>% filter(week %in% EARLY, !is.na(p)) %>% group_by(species) %>%
  summarise(p_early = min(p), week_early = week[which.min(p)],
            q_early = min(q_week), .groups = "drop")
screen <- screen_raw %>%
  select(species, week, did = estimate, p, q_week) %>%
  pivot_wider(names_from = week, values_from = c(did, p, q_week), names_glue = "{.value}_w{week}") %>%
  right_join(early_rank, by = "species") %>%
  left_join(screen_raw %>% group_by(species) %>%
              summarise(n_weeks_sig = sum(p_fdr < 0.05, na.rm = TRUE),
                        singular = any(singular, na.rm = TRUE), .groups = "drop"), by = "species") %>%
  select(species, p_early, week_early, q_early, n_weeks_sig, singular, everything()) %>%
  arrange(p_early)

did_species <- screen_raw %>% select(species, week, did = estimate, p, p_fdr, q_week, stars) %>%
  arrange(species, week)
write_csv(screen, file.path(out_dir, "lmm_species_screen.csv"))
write_csv(did_species, file.path(out_dir, "lmm_species_did_per_week.csv"))

cat("\nTop species by the smaller of the week 1 and week 2 p-values:\n")
print(screen %>% head(10) %>%
        select(species, p_early, week_early, q_early, did_w1, p_w1, did_w2, p_w2, n_weeks_sig) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3))), width = Inf)
cat(sprintf("\nSpecies with BH q < 0.1 at week 1: %d; at week 2: %d\n",
            sum(screen$q_week_w1 < 0.1, na.rm = TRUE), sum(screen$q_week_w2 < 0.1, na.rm = TRUE)))
cat(sprintf("Species with at least one week at FDR q < 0.05 within that species: %d\n",
            sum(screen$n_weeks_sig > 0, na.rm = TRUE)))
cat("\nWeeks at which the arms differ most often (within-species FDR q < 0.05):\n")
print(did_species %>% filter(p_fdr < 0.05) %>% count(week, name = "n_species"))

# Line plots of the 20 species ranked highest on the early weeks. The p-values sit inside the
# panels, not in the facet strip: the week 1 and week 2 results at the bottom, and a star at
# each week whose difference in differences passes FDR within that species.
top_sp <- head(screen$species, 20)
lg <- map(top_sp, ~ log10(abund[, .x] + SPECIES_PC)) %>% set_names(top_sp) %>% as_tibble() %>%
  mutate(sample_key = meta$sample_key)
pdat <- part %>% select(sample_key, arm, week) %>% left_join(lg, by = "sample_key") %>%
  pivot_longer(all_of(top_sp), names_to = "species", values_to = "value") %>%
  mutate(species = factor(species, levels = top_sp))
msd <- pdat %>% group_by(arm, week, species) %>%
  summarise(mean = mean(value), se = sd(value) / sqrt(n()), .groups = "drop")
# Donor mean per species, on the same log10 scale: the level the donor arm is moving towards
donor_mean <- map_dfr(top_sp, ~ tibble(
  species = .x,
  mean = mean(log10(abund[meta$role == "donor", .x] + SPECIES_PC), na.rm = TRUE))) %>%
  mutate(species = factor(species, levels = top_sp))
facet_lab <- setNames(pretty_species(top_sp), top_sp)
panel_top <- pdat %>% group_by(species) %>% summarise(ytop = max(value, na.rm = TRUE), .groups = "drop")
star_dat <- did_species %>% filter(species %in% top_sp, p_fdr < 0.05) %>%
  mutate(species = factor(species, levels = top_sp)) %>% left_join(panel_top, by = "species")
omni_dat <- screen %>% filter(species %in% top_sp) %>%
  mutate(species = factor(species, levels = top_sp),
         label = sprintf("wk1 p = %s | wk2 p = %s", fmt_p(p_w1), fmt_p(p_w2)))

top_plot <- ggplot(msd, aes(week, mean, colour = arm, group = arm)) +
  geom_hline(data = donor_mean, aes(yintercept = mean), inherit.aes = FALSE,
             colour = group_colors[["Stool donor"]], linetype = "dashed", linewidth = 0.4) +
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
  labs(title = "Species ranked by the Donor - Autologous change from baseline at week 1 or week 2",
       x = "Week",
       y = "log10(relative abundance, %)") +
  theme_Publication() + theme(strip.text = element_text(size = 8, face = "bold.italic"))
ggsave(file.path(out_dir, "lmm_species_top10_lineplots.pdf"), top_plot, width = 16, height = 16, device = cairo_pdf)

cat("\nWritten to", out_dir, "\n")
