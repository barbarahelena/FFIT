# =============================================================================
# 6_tcam_plots.R - TCAM scores, loadings and line plots (after 4_tcam.py)
#
# Adapted from the DKFZ ALS analysis (sexdifferences_als/scripts/2_7_tcamplots.R).
#   - F1 vs F2 scatter, one point per participant, with a PERMANOVA for arm on the F1-F2
#     coordinates (Euclidean, 999 permutations), plus F1-F3 (the factors up to ~20% of the
#     variance) in the table
#   - loading barplots: the 10 most positive and 10 most negative species of F1 and F2
#   - line plots of the 5 most positive and 5 most negative species of F1 and F2 over weeks
#     0-6, mean +/- SE per arm, on the observed data of all participants (no imputation; the
#     two left out of TCAM are shown too). The dashed line is the donors' mean.
# A participant with a positive score on a factor gained the positive-loading species and lost
# the negative-loading ones relative to their own baseline.
#
# Input : <tcam_dir>/pythonoutput/, data/processed/microbiome/
# Output: <tcam_dir>/routput/
# Run   : Rscript scripts/microbiome/6_tcam_plots.R [tcam_dir]
#         tcam_dir defaults to results/microbiome/tcam; for the sensitivity run without FF025
#         and FF012 (see 4_tcam.py) pass results/microbiome/tcam_sensitivity.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(ggthemes)
  library(vegan)
})
source("scripts/assets/theme_publication.R")
arm_levels <- c("Autologous", "Donor")   # Autologous is the reference arm
desulfo_species <- c("Desulfovibrio_piger", "Desulfovibrio_fairfieldensis")
# Arm colours as in scripts/fructose_modelling/03_group_summary_shared_kel.R; donors from the
# same ColorBrewer Dark2 palette
group_colors <- c("Stool donor" = "#7570b3", Autologous = "#1b9e77", Donor = "#d95f02")
group_labels <- c("Stool donor" = "Donors", Autologous = "Autologous FMT", Donor = "Donor FMT")
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
# Pseudocount for log10: half the smallest non-zero value
half_min_pseudocount <- function(x) min(x[x > 0]) / 2
# log10(x + pseudocount), the pseudocount taken from `ref` (all participant-weeks and donors), so
# a species gets the same pseudocount whichever subset is plotted or modelled
log10_pc <- function(x, ref = x) log10(x + half_min_pseudocount(ref))
pretty_species <- function(x) str_replace_all(x, "_", " ")
args <- commandArgs(trailingOnly = TRUE)
tcam_dir <- if (length(args) >= 1) args[1] else "results/microbiome/tcam"
py_dir  <- file.path(tcam_dir, "pythonoutput")
out_dir <- file.path(tcam_dir, "routput")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

N_LOAD_BAR  <- 10   # species per sign in the loading barplots
N_LOAD_LINE <- 5    # species per sign in the line plots

# ---- Data ----------------------------------------------------------------------------
scores   <- read_csv(file.path(py_dir, "df_scores.csv"), show_col_types = FALSE)
loadings <- read_csv(file.path(py_dir, "df_loadings.csv"), show_col_types = FALSE)
expvar   <- read_csv(file.path(py_dir, "explained_variance.csv"), show_col_types = FALSE)
subjects <- read_csv("data/processed/microbiome/tcam_subjects.csv", show_col_types = FALSE)

fcols <- names(scores)[-1]                     # "F1:8.76%", ...
fshort <- str_extract(fcols, "^F[0-9]+")
names(scores)[-1] <- fshort; names(loadings)[-1] <- fshort
flab <- setNames(sprintf("%s (%.1f%%)", fshort, expvar$explained_variance_pct), fshort)

scores <- scores %>% left_join(subjects %>% select(subject, arm, sex), by = "subject") %>%
  mutate(arm = factor(arm, levels = arm_levels))
stopifnot(!anyNA(scores$arm))
left_out <- setdiff(subjects$subject, scores$subject)   # participants left out with --exclude
run_note <- if (length(left_out)) paste0(" [without ", paste(left_out, collapse = ", "), "]") else ""
if (length(left_out)) cat("Sensitivity run, without:", paste(left_out, collapse = ", "), "\n")

# ---- PERMANOVA and per-factor tests ---------------------------------------------------------
set.seed(1234)
permanova <- function(fs) {
  res <- adonis2(dist(scores[fs], method = "euclidean") ~ arm, data = scores, permutations = 999)
  tibble(factors = paste(fs, collapse = "+"), R2 = res$R2[1], F = res$F[1], p = res$`Pr(>F)`[1])
}
n20 <- which(expvar$cumulative_pct >= 20)[1]
perm_res <- bind_rows(permanova(c("F1", "F2")), permanova(fshort[seq_len(n20)]))
factor_tests <- map_dfr(fshort[1:5], function(f) {
  tibble(factor = f, explained_pct = expvar$explained_variance_pct[expvar$factor == f],
         median_autologous = median(scores[[f]][scores$arm == "Autologous"]),
         median_donor = median(scores[[f]][scores$arm == "Donor"]),
         p_wilcoxon = wilcox.test(as.formula(paste(f, "~ arm")), data = scores, exact = FALSE)$p.value)
})
# How much of each factor comes from a single participant (share of the factor's sum of
# squared scores). A factor dominated by one participant describes that participant's
# trajectory, not a shared change.
dominance <- map_dfr(fshort[1:5], function(f) {
  ss <- scores[[f]]^2
  tibble(factor = f, top_subject = scores$subject[which.max(ss)],
         top_subject_arm = as.character(scores$arm[which.max(ss)]),
         top_subject_share = max(ss) / sum(ss))
})
write_csv(dominance, file.path(out_dir, "factor_dominance.csv"))
cat("Share of each factor from its most extreme participant:\n"); print(dominance)
if (any(dominance$top_subject_share[1:2] > 0.5)) {
  warning("F1 or F2 is mostly one participant (see factor_dominance.csv); read the loadings with care.")
}

write_csv(perm_res, file.path(out_dir, "permanova_arm.csv"))
write_csv(factor_tests, file.path(out_dir, "factor_scores_wilcoxon.csv"))
cat("PERMANOVA (arm):\n"); print(perm_res)
cat("\nFactor scores by arm (Wilcoxon):\n"); print(factor_tests)

# ---- Scatter -----------------------------------------------------------------------------------
ann <- sprintf("PERMANOVA arm (F1+F2): R\u00b2 = %.3f, p = %s", perm_res$R2[1], fmt_p(perm_res$p[1]))
scatter <- ggplot(scores, aes(F1, F2, colour = arm, fill = arm)) +
  stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, linewidth = 0.3) +
  geom_point(size = 3.5, shape = 21, colour = "grey15", alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = subject), size = 2.3, colour = "grey30", max.overlaps = 30,
                           show.legend = FALSE) +
  scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_fill_manual(values = group_colors, labels = group_labels, name = NULL) +
  labs(title = "TCAM: change from baseline (weeks 0-6)", subtitle = paste0(ann, run_note),
       x = flab[["F1"]], y = flab[["F2"]]) +
  theme_Publication()
ggsave(file.path(out_dir, "f1f2_scatter.pdf"), scatter, width = 6, height = 6, device = cairo_pdf)

score_box <- scores %>% select(subject, arm, F1, F2) %>%
  pivot_longer(c(F1, F2), names_to = "factor", values_to = "score") %>%
  mutate(factor = factor(factor, labels = flab[c("F1", "F2")])) %>%
  ggplot(aes(arm, score, fill = arm)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, alpha = 0.8) +
  geom_jitter(width = 0.1, height = 0, size = 1.8, alpha = 0.8) +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 3.2) +
  scale_fill_manual(values = group_colors, labels = group_labels, guide = "none") +
  scale_x_discrete(labels = group_labels) +
  facet_wrap(~ factor, scales = "free_y") +
  labs(title = "TCAM factor scores by arm", x = NULL, y = "Score") +
  theme_Publication()
ggsave(file.path(out_dir, "factor_scores_boxplot.pdf"), score_box, width = 7, height = 5)

# ---- Loading barplots -------------------------------------------------------------------------
top_loadings <- function(f, n) {
  loadings %>% select(species, value = all_of(f)) %>% arrange(desc(value)) %>%
    slice(c(seq_len(n), (n() - n + 1):n())) %>%
    mutate(direction = if_else(value > 0, "positive", "negative"))
}
plot_loadings <- function(f) {
  top_loadings(f, N_LOAD_BAR) %>%
    ggplot(aes(x = reorder(pretty_species(species), value), y = value, fill = direction)) +
    geom_col(colour = "grey20", linewidth = 0.2) +
    coord_flip() +
    scale_fill_manual(values = c(positive = "#d95f02", negative = "#1b9e77"), guide = "none") +
    labs(title = paste0("TCAM ", flab[[f]], run_note), x = NULL, y = "Loading",
         caption = "Positive: gained relative to baseline by participants with a high score.") +
    theme_Publication() +
    theme(axis.text.y = element_text(face = "italic"))
}
for (f in c("F1", "F2")) {
  ggsave(file.path(out_dir, sprintf("loading_%s.pdf", tolower(f))), plot_loadings(f), width = 8, height = 7)
}

# ---- Line plots ----------------------------------------------------------------------------------
meta <- read_csv("data/processed/microbiome/ffit_mb_meta.csv", show_col_types = FALSE)
abund <- readRDS("data/processed/microbiome/ffit_mb_abundance.RDS")   # %, rows match meta
stopifnot(identical(rownames(abund), meta$sample_key))
part_meta <- meta %>% filter(role == "participant") %>% mutate(arm = factor(arm, levels = arm_levels))
donor_meta <- meta %>% filter(role == "donor")

lineplot_species <- function(f) {
  sel <- top_loadings(f, N_LOAD_LINE)
  sp <- sel$species
  # log10 with a per-species pseudocount from all participant-weeks and donors
  lg <- map(sp, ~ log10_pc(abund[, .x])) %>% set_names(sp) %>% as_tibble() %>%
    mutate(sample_key = meta$sample_key)
  pdat <- part_meta %>% select(sample_key, subject, arm, week) %>% left_join(lg, by = "sample_key") %>%
    pivot_longer(all_of(sp), names_to = "species", values_to = "value")
  ddat <- donor_meta %>% select(sample_key) %>% left_join(lg, by = "sample_key") %>%
    pivot_longer(all_of(sp), names_to = "species", values_to = "value") %>%
    group_by(species) %>% summarise(donor_mean = mean(value), .groups = "drop")
  msd <- pdat %>% group_by(arm, week, species) %>%
    summarise(mean = mean(value), se = sd(value) / sqrt(n()), .groups = "drop")
  facet_lab <- setNames(sprintf("%s\n(loading %+.2f)", pretty_species(sel$species), sel$value), sel$species)
  lvls <- sel$species   # most positive first, then most negative
  fix <- function(x) mutate(x, species = factor(species, levels = lvls))
  ggplot(fix(msd), aes(week, mean, colour = arm, group = arm)) +
    geom_hline(data = fix(ddat), aes(yintercept = donor_mean), colour = group_colors[["Stool donor"]],
               linetype = "dashed", linewidth = 0.4) +
    geom_jitter(data = fix(pdat), aes(y = value), width = 0.12, height = 0, size = 0.8, alpha = 0.5) +
    geom_line(linewidth = 0.8) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
    geom_point(size = 1.5) +
    scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
    scale_x_continuous(breaks = 0:6) +
    facet_wrap(~ species, scales = "free_y", nrow = 2, labeller = as_labeller(facet_lab)) +
    labs(title = sprintf("Species with the highest (top row) and lowest (bottom row) TCAM %s loadings%s", f, run_note),
         x = "Week", y = "log10(relative abundance, %)",
         caption = "Mean \u00b1 SE per arm; points are participants; dashed line: donor mean.") +
    theme_Publication() +
    theme(strip.text = element_text(size = 8, face = "bold.italic"))
}
for (f in c("F1", "F2")) {
  ggsave(file.path(out_dir, sprintf("lineplots_%s.pdf", tolower(f))), lineplot_species(f),
         width = 16, height = 8, device = cairo_pdf)
}

# Loadings of the Desulfovibrio species kept in TCAM
des_load <- loadings %>% select(species, F1:F5) %>%
  mutate(across(F1:F5, ~ rank(-.x), .names = "{.col}_rank")) %>%
  filter(species %in% desulfo_species)
write_csv(des_load, file.path(out_dir, "desulfovibrio_loadings.csv"))
cat(sprintf("\nDesulfovibrio loadings (rank of %d, 1 = most positive):\n", nrow(loadings))); print(des_load)
cat("\nWritten to", out_dir, "\n")
