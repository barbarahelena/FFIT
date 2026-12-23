# =============================================================================
# 16S/2_cross_sectional.R - duodenal alpha and beta diversity before and after FMT
#
# The 16S counterpart of ../2_cross_sectional.R. Four groups: each arm at baseline (week 0) and
# at week 6. There are no donor biopsies and no week 1, so the donor reference and the week 1
# comparisons of the stool analysis have no counterpart here, and Desulfovibrio is not detected
# in any biopsy.
#
# Tests (all two-sided, exploratory), the same as for the stool data:
#   - Wilcoxon rank-sum between the arms at each visit
#   - Wilcoxon signed-rank within an arm, baseline vs week 6, on the subjects with both visits
#   - Beta diversity: Bray-Curtis PCoA, PERMANOVA for the same comparisons (permutations
#     restricted to within a subject for the paired ones)
#   - Bray-Curtis shift: each participant's distance from their own baseline biopsy, Donor vs
#     Autologous. This stands in for the stool analysis's distance to the donors: did the
#     duodenal community move further after donor FMT than after autologous FMT?
# BH-adjusted q-values across the four pairwise comparisons of each outcome. Brackets only where
# the unadjusted p is below 0.05; every comparison is in the tests tables.
#
# Alpha and beta diversity are on rarefied counts (depth and repetitions set in
# 16S/1_datacleaning.R); Bray-Curtis is averaged over the same number of rarefactions.
#
# Input : data/processed/microbiome/16S/ (16S/1_datacleaning.R)
# Output: results/microbiome/16S/cross_sectional/
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(ggthemes)
  library(vegan)
})
source("scripts/assets/theme_publication.R")
source("scripts/assets/palettes.R")
in_dir  <- "data/processed/microbiome/16S"
out_dir <- "results/microbiome/16S/cross_sectional"
group_colors <- GROUP_COLORS
group_labels <- c(Autologous = "Autologous FMT", Donor = "Donor FMT")
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

meta <- read_csv(file.path(in_dir, "ffit_16s_meta.csv"), show_col_types = FALSE)
counts <- readRDS(file.path(in_dir, "ffit_16s_counts.RDS"))
stopifnot(identical(rownames(counts), meta$sample_key))

# ---- Analysis groups -------------------------------------------------------------
VISITS <- c(BL = 0, W6 = 6)
VISIT_LABELS <- c(BL = "baseline", W6 = "week 6")
CAT_LEVELS <- c(paste0("Autologous_", names(VISITS)), paste0("Donor_", names(VISITS)))
CAT_LABELS <- c(Autologous_BL = "Autologous\nbaseline", Autologous_W6 = "Autologous\nweek 6",
                Donor_BL = "Donor FMT\nbaseline", Donor_W6 = "Donor FMT\nweek 6")
CAT_COLORS <- arm_visit_colors(names(VISITS))   # arm hue, visit lightness

d <- meta %>%
  mutate(visit = names(VISITS)[match(week, VISITS)],
         cat = factor(paste0(arm, "_", visit), levels = CAT_LEVELS))
cat("Biopsies per group:\n"); print(table(d$cat))

COMPARISONS <- bind_rows(
  tibble(arm = c("Autologous", "Donor")) %>%
    transmute(group1 = paste0(arm, "_BL"), group2 = paste0(arm, "_W6"), paired = TRUE),
  tibble(v = names(VISITS)) %>%
    transmute(group1 = paste0("Autologous_", v), group2 = paste0("Donor_", v), paired = FALSE)
)

paired_values <- function(d, var, g1, g2) {
  w <- d %>% filter(cat %in% c(g1, g2)) %>% select(subject, cat, y = all_of(var)) %>%
    pivot_wider(names_from = cat, values_from = y) %>% drop_na()
  list(x = w[[g1]], y = w[[g2]])
}

#' Pairwise Wilcoxon tests for one numeric outcome
compare_numeric <- function(d, var) {
  pmap_dfr(COMPARISONS, function(group1, group2, paired) {
    if (paired) {
      pv <- paired_values(d, var, group1, group2)
      p <- suppressWarnings(wilcox.test(pv$x, pv$y, paired = TRUE, exact = FALSE)$p.value)
      tibble(n1 = length(pv$x), n2 = length(pv$y), median1 = median(pv$x), median2 = median(pv$y),
             test = "Wilcoxon signed-rank", p = p)
    } else {
      x <- d[[var]][d$cat == group1]; y <- d[[var]][d$cat == group2]
      p <- suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value)
      tibble(n1 = length(x), n2 = length(y), median1 = median(x), median2 = median(y),
             test = "Wilcoxon rank-sum", p = p)
    }
  }) %>% bind_cols(COMPARISONS, .) %>%
    mutate(q_BH = p.adjust(p, "BH"), outcome = var, .before = 1)
}

#' Boxplot of the four groups, lines joining a participant's two biopsies, brackets at p < 0.05
plot_numeric <- function(d, var, tests, ylab, title) {
  sig <- tests %>% filter(!is.na(p), p < 0.05)
  rng <- range(d[[var]], na.rm = TRUE); step <- diff(rng) * 0.08
  sig <- sig %>% mutate(y.position = rng[2] + step * seq_len(n()), label = paste0("p=", fmt_p(p)))
  pairs <- d %>% group_by(subject) %>% filter(n() > 1) %>% ungroup()
  pl <- ggplot(d, aes(x = cat, y = .data[[var]])) +
    geom_boxplot(aes(fill = cat), outlier.shape = NA, width = 0.6, alpha = 0.8) +
    geom_line(data = pairs, aes(group = subject), colour = "grey60", linewidth = 0.3) +
    geom_point(size = 1.5, colour = "grey15", alpha = 0.8)
  if (nrow(sig) > 0) {
    pl <- pl + ggpubr::stat_pvalue_manual(sig, label = "label", y.position = "y.position",
                                          tip.length = 0.01, size = 2.6, bracket.size = 0.3)
  }
  pl +
    scale_fill_manual(values = CAT_COLORS, guide = "none") +
    scale_x_discrete(labels = CAT_LABELS) +
    labs(title = title, x = NULL, y = ylab) +
    theme_Publication() +
    theme(legend.position = "none")
}

# ---- Alpha diversity ----------------------------------------------------------------------
depth <- unique(meta$rarefy_depth)
div_vars <- c(richness = "ASV richness", shannon = "Shannon index")
div_tests <- map_dfr(names(div_vars), ~ compare_numeric(d, .x))
div_plots <- imap(div_vars, ~ plot_numeric(d, .y, div_tests %>% filter(outcome == .y),
                                           sprintf("%s (rarefied to %d reads)", .x, depth), .x))
ggsave(file.path(out_dir, "diversity_boxplots.pdf"),
       ggarrange(plotlist = div_plots, ncol = 2), width = 11, height = 6)

# ---- Beta diversity -----------------------------------------------------------------------
# Bray-Curtis averaged over rarefactions to the same depth as the alpha diversity
# (vegan::avgdist), so that read depth, which varies forty-fold between biopsies, does not
# drive the distances.
set.seed(211202)
bray <- avgdist(counts, sample = depth, iterations = 100, dmethod = "bray")
bray_m <- as.matrix(bray)[d$sample_key, d$sample_key]
bray <- as.dist(bray_m)
saveRDS(bray, file.path(in_dir, "ffit_16s_bray_rarefied.RDS"))

N_PERM <- 999

#' PERMANOVA for one pair of groups, on the biopsies of those two groups only
permanova_pair <- function(group1, group2, paired) {
  idx <- which(d$cat %in% c(group1, group2))
  dd <- d[idx, ]
  if (paired) {
    keep <- dd$subject %in% names(which(table(dd$subject) == 2))
    idx <- idx[keep]; dd <- dd[keep, ]
    ctrl <- permute::how(blocks = factor(dd$subject), nperm = N_PERM)
    res <- adonis2(as.dist(bray_m[idx, idx]) ~ droplevels(dd$cat), permutations = ctrl, by = "terms")
  } else {
    res <- adonis2(as.dist(bray_m[idx, idx]) ~ droplevels(dd$cat), permutations = N_PERM, by = "terms")
  }
  tibble(n = length(idx), R2 = res$R2[1], F = res$F[1], p = res$`Pr(>F)`[1])
}
set.seed(1234)
beta_tests <- COMPARISONS %>%
  bind_cols(pmap_dfr(COMPARISONS, permanova_pair)) %>%
  mutate(test = if_else(paired, "PERMANOVA, permuted within subject", "PERMANOVA"),
         q_BH = p.adjust(p, "BH"))
write_csv(beta_tests, file.path(out_dir, "tests_beta_diversity.csv"))
cat("\nBeta diversity (Bray-Curtis PERMANOVA):\n")
print(beta_tests %>% select(group1, group2, test, n, R2, p, q_BH) %>%
        mutate(across(c(R2, p, q_BH), ~ signif(.x, 3))), n = Inf)

# Dispersion check: PERMANOVA cannot tell a shift in location from a difference in spread
disp <- betadisper(bray, d$cat)
set.seed(1234)
disp_p <- permutest(disp, permutations = N_PERM)$tab$`Pr(>F)`[1]
cat(sprintf("Homogeneity of dispersion across the four groups (betadisper): p = %s\n", fmt_p(disp_p)))

# PCoA on all biopsies at once: the two visits share one set of axes
pco <- cmdscale(bray, k = 2, eig = TRUE)
ev <- 100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0])
pc <- tibble(sample_key = d$sample_key, PCo1 = pco$points[, 1], PCo2 = pco$points[, 2]) %>%
  left_join(d %>% select(sample_key, subject, arm, visit), by = "sample_key") %>%
  mutate(visit = factor(visit, levels = names(VISITS), labels = VISIT_LABELS))
ann <- imap_dfr(VISIT_LABELS, function(label, v) {
  arm_vs_arm <- beta_tests %>% filter(group1 == paste0("Autologous_", v), group2 == paste0("Donor_", v))
  tibble(visit = label, label = sprintf("autologous vs donor FMT: p = %s", fmt_p(arm_vs_arm$p)))
}) %>% mutate(visit = factor(visit, levels = VISIT_LABELS))
pcoa_plot <- ggplot(pc, aes(PCo1, PCo2, colour = arm, fill = arm)) +
  stat_ellipse(geom = "polygon", alpha = 0.15, level = 0.95, linewidth = 0.3) +
  geom_point(size = 2.2, shape = 21, colour = "grey20", alpha = 0.9) +
  geom_text(data = ann, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.03, vjust = 1.5, size = 2.6) +
  scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_fill_manual(values = group_colors, labels = group_labels, name = NULL) +
  facet_wrap(~ visit) +
  labs(title = "Bray-Curtis PCoA, duodenal biopsies", x = sprintf("PCo1 (%.1f%%)", ev[1]),
       y = sprintf("PCo2 (%.1f%%)", ev[2])) +
  theme_Publication()
ggsave(file.path(out_dir, "beta_diversity_pcoa.pdf"), pcoa_plot, width = 10, height = 5.5,
       device = cairo_pdf)

# Each participant's own trajectory: baseline to week 6, one panel per arm, so the within-arm
# PERMANOVA can be read off the plot
traj <- pc %>% group_by(subject) %>% filter(n() == 2) %>% arrange(subject, visit) %>% ungroup()
ann_w <- beta_tests %>% filter(paired) %>%
  transmute(arm = str_remove(group1, "_BL$"),
            label = sprintf("baseline vs week 6: p = %s", fmt_p(p)))
traj_plot <- ggplot(pc, aes(PCo1, PCo2)) +
  geom_path(data = traj, aes(group = subject), colour = "grey55", linewidth = 0.3,
            arrow = grid::arrow(length = grid::unit(0.12, "cm"), type = "closed")) +
  geom_point(aes(fill = paste0(arm, "_", names(VISITS)[match(visit, VISIT_LABELS)])),
             shape = 21, size = 2.2, colour = "grey20") +
  geom_text(data = ann_w, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.03, vjust = 1.5, size = 2.6) +
  scale_fill_manual(values = CAT_COLORS, labels = str_replace(CAT_LABELS, "\n", " "), name = NULL) +
  facet_wrap(~ arm, labeller = as_labeller(group_labels)) +
  labs(title = "Change from baseline to week 6", x = sprintf("PCo1 (%.1f%%)", ev[1]),
       y = sprintf("PCo2 (%.1f%%)", ev[2])) +
  theme_Publication()
ggsave(file.path(out_dir, "beta_diversity_pcoa_trajectories.pdf"), traj_plot, width = 10, height = 5.5,
       device = cairo_pdf)

# ---- Bray-Curtis shift from baseline ---------------------------------------------------------
shift <- d %>% filter(week == 6) %>%
  mutate(bl_key = paste0(subject, "_WK0")) %>%
  filter(bl_key %in% d$sample_key) %>%
  mutate(shift = bray_m[cbind(sample_key, bl_key)])
shift_test <- tibble(
  outcome = "Bray-Curtis distance, week 6 to own baseline",
  group1 = "Autologous", group2 = "Donor", test = "Wilcoxon rank-sum",
  n1 = sum(shift$arm == "Autologous"), n2 = sum(shift$arm == "Donor"),
  median1 = median(shift$shift[shift$arm == "Autologous"]),
  median2 = median(shift$shift[shift$arm == "Donor"]),
  p = wilcox.test(shift ~ arm, data = shift, exact = FALSE)$p.value)
write_csv(shift_test, file.path(out_dir, "tests_shift_from_baseline.csv"))
write_csv(shift %>% select(subject, arm, shift), file.path(out_dir, "shift_from_baseline.csv"))
cat("\nBray-Curtis shift from baseline to week 6:\n")
print(shift_test %>% mutate(across(where(is.double), ~ signif(.x, 3))), width = Inf)

shift_plot <- ggplot(shift, aes(arm, shift, fill = arm)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.8) +
  geom_jitter(width = 0.1, height = 0, size = 1.6, colour = "grey15", alpha = 0.8) +
  annotate("text", x = 1.5, y = max(shift$shift) * 1.06,
           label = sprintf("p = %s", fmt_p(shift_test$p)), size = 3) +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_x_discrete(labels = group_labels) +
  labs(title = "Shift from baseline", x = NULL,
       y = "Bray-Curtis distance, week 6 to own baseline") +
  theme_Publication()
ggsave(file.path(out_dir, "beta_shift_from_baseline.pdf"), shift_plot, width = 5, height = 6)

# ---- Tables ----------------------------------------------------------------------------------
summ <- d %>% group_by(cat) %>%
  summarise(n = n(), across(c(richness, shannon, depth),
                            list(median = median, q1 = ~ quantile(.x, 0.25), q3 = ~ quantile(.x, 0.75))),
            .groups = "drop")
write_csv(summ, file.path(out_dir, "summary_by_group.csv"))
write_csv(div_tests, file.path(out_dir, "tests_diversity.csv"))

cat("\nAlpha diversity tests:\n")
print(div_tests %>% select(outcome, group1, group2, test, n1, n2, median1, median2, p, q_BH) %>%
        mutate(across(c(median1, median2, p, q_BH), ~ signif(.x, 3))), n = Inf, width = Inf)
cat("\nWritten to", out_dir, "\n")
