# =============================================================================
# 2_cross_sectional.R - diversity, beta diversity and Desulfovibrio at three visits
#
# Seven groups: stool donors (replicates averaged), and each arm at baseline (week 0,
# replicates averaged), one week after FMT and at week 6. Week 1 is in because week 6 is late:
# an effect of the transplant may have come and gone by then. The donors appear once and serve
# as the reference for all three visits.
#
# Tests (all two-sided, exploratory):
#   - Wilcoxon rank-sum between independent groups (arm vs arm, donors vs each arm)
#   - Wilcoxon signed-rank within an arm, baseline vs week 1 and vs week 6, on the subjects with
#     both visits
#   - Kruskal-Wallis across donors and the two arms, at each visit
#   - Desulfovibrio detection: Fisher's exact test between groups, exact McNemar within an arm
#   - Beta diversity: Bray-Curtis PCoA, PERMANOVA for the same comparisons (restricted to
#     permutations within a subject for the paired ones), and the distance from each participant
#     to the donors
# BH-adjusted q-values are computed across the 13 pairwise comparisons of each outcome. The
# plots carry a bracket only where the unadjusted p is below 0.05; every comparison, significant
# or not, is in the tests tables.
#
# Input : data/processed/microbiome/ (1_datacleaning.R)
# Output: results/microbiome/cross_sectional/
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(ggthemes)
  library(vegan)
})
source("scripts/assets/theme_publication.R")
out_dir <- "results/microbiome/cross_sectional"
desulfo_vars   <- c("Desulfovibrio_piger", "Desulfovibrio_fairfieldensis", "Desulfovibrio_total")
desulfo_labels <- c(Desulfovibrio_piger = "D. piger", Desulfovibrio_fairfieldensis = "D. fairfieldensis",
                    Desulfovibrio_total = "Desulfovibrio (genus total)")
# Arm colours as in scripts/fructose_modelling/03_group_summary_shared_kel.R; donors from the
# same ColorBrewer Dark2 palette
group_colors <- c("Stool donor" = "#7570b3", Autologous = "#1b9e77", Donor = "#d95f02")
group_labels <- c("Stool donor" = "Donors", Autologous = "Autologous FMT", Donor = "Donor FMT")
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
# Pseudocount for log10: half the smallest non-zero value
half_min_pseudocount <- function(x) min(x[x > 0]) / 2
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

meta <- read_csv("data/processed/microbiome/ffit_mb_meta.csv", show_col_types = FALSE)

# ---- Analysis groups -------------------------------------------------------------
VISITS <- c(BL = 0, W1 = 1, W6 = 6)
VISIT_LABELS <- c(BL = "baseline", W1 = "week 1", W6 = "week 6")
CAT_LEVELS <- c("Donors", paste0("Autologous_", names(VISITS)), paste0("Donor_", names(VISITS)))
CAT_LABELS <- c(Donors = "Donors",
                Autologous_BL = "Autologous\nbaseline", Autologous_W1 = "Autologous\nweek 1",
                Autologous_W6 = "Autologous\nweek 6",
                Donor_BL = "Donor FMT\nbaseline", Donor_W1 = "Donor FMT\nweek 1",
                Donor_W6 = "Donor FMT\nweek 6")

d <- meta %>%
  filter(role == "donor" | week %in% VISITS) %>%
  mutate(visit = names(VISITS)[match(week, VISITS)],
         cat = if_else(role == "donor", "Donors", paste0(arm, "_", visit)),
         cat = factor(cat, levels = CAT_LEVELS))

# log10 abundances; the pseudocount (half the smallest non-zero value) comes from all
# participant-weeks and donors, so it is the same here as in 3_lmms.R
for (v in desulfo_vars) {
  d[[paste0(v, "_log10")]] <- log10(d[[v]] + half_min_pseudocount(meta[[v]]))
}

cat("Units per group:\n"); print(table(d$cat))

# Comparisons: unpaired between groups, paired within an arm
COMPARISONS <- bind_rows(
  # within an arm, each follow-up visit against that arm's own baseline
  expand_grid(arm = c("Autologous", "Donor"), to = c("W1", "W6")) %>%
    transmute(group1 = paste0(arm, "_BL"), group2 = paste0(arm, "_", to), paired = TRUE),
  # the two arms against each other at each visit
  tibble(v = names(VISITS)) %>%
    transmute(group1 = paste0("Autologous_", v), group2 = paste0("Donor_", v), paired = FALSE),
  # the donors against each arm at each visit
  expand_grid(arm = c("Autologous", "Donor"), v = names(VISITS)) %>%
    transmute(group1 = "Donors", group2 = paste0(arm, "_", v), paired = FALSE)
)

paired_values <- function(d, var, g1, g2) {
  w <- d %>% filter(cat %in% c(g1, g2)) %>% select(subject, cat, y = all_of(var)) %>%
    pivot_wider(names_from = cat, values_from = y) %>% drop_na()
  list(x = w[[g1]], y = w[[g2]])
}

#' Pairwise Wilcoxon tests and Kruskal-Wallis tests for one numeric outcome
compare_numeric <- function(d, var) {
  pw <- pmap_dfr(COMPARISONS, function(group1, group2, paired) {
    if (paired) {
      pv <- paired_values(d, var, group1, group2)
      p <- suppressWarnings(wilcox.test(pv$x, pv$y, paired = TRUE, exact = FALSE)$p.value)
      if (is.nan(p)) p <- NA_real_   # no non-zero differences (e.g. undetected at both visits)
      tibble(n1 = length(pv$x), n2 = length(pv$y), median1 = median(pv$x), median2 = median(pv$y),
             test = "Wilcoxon signed-rank", p = p)
    } else {
      x <- d[[var]][d$cat == group1]; y <- d[[var]][d$cat == group2]
      p <- suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value)
      if (is.nan(p)) p <- NA_real_   # all values tied (e.g. undetected in both groups)
      tibble(n1 = length(x), n2 = length(y), median1 = median(x), median2 = median(y),
             test = "Wilcoxon rank-sum", p = p)
    }
  }) %>% bind_cols(COMPARISONS, .) %>%
    mutate(q_BH = p.adjust(p, "BH"))
  kw <- imap_dfr(VISIT_LABELS, function(label, v) {
    visit <- label
    sel <- c("Donors", paste0("Autologous_", v), paste0("Donor_", v))
    dd <- d %>% filter(cat %in% sel)
    tibble(group1 = paste(sel, collapse = " / "), group2 = NA_character_, paired = FALSE,
           n1 = nrow(dd), n2 = NA_integer_, median1 = NA_real_, median2 = NA_real_,
           test = paste("Kruskal-Wallis,", visit),
           p = kruskal.test(dd[[var]], droplevels(dd$cat))$p.value, q_BH = NA_real_)
  })
  bind_rows(pw, kw) %>% mutate(outcome = var, .before = 1)
}

#' Boxplot of the seven groups, lines joining a participant's visits, and a bracket on each
#' comparison that reaches p < 0.05. Comparisons that do not are left off the plot and read
#' from the tests table instead.
plot_numeric <- function(d, var, tests, ylab, title) {
  sig <- tests %>% filter(!is.na(group2), !is.na(p), p < 0.05)
  rng <- range(d[[var]], na.rm = TRUE); step <- diff(rng) * 0.08
  sig <- sig %>% mutate(y.position = rng[2] + step * seq_len(n()), label = paste0("p=", fmt_p(p)))
  pairs <- d %>% filter(role == "participant") %>% group_by(subject) %>% filter(n() > 1) %>% ungroup()
  pl <- ggplot(d, aes(x = cat, y = .data[[var]])) +
    geom_boxplot(aes(fill = group), outlier.shape = NA, width = 0.6, alpha = 0.8) +
    geom_line(data = pairs, aes(group = subject), colour = "grey60", linewidth = 0.3) +
    geom_point(size = 1.5, colour = "grey15", alpha = 0.8)
  if (nrow(sig) > 0) {
    pl <- pl + ggpubr::stat_pvalue_manual(sig, label = "label", y.position = "y.position",
                                          tip.length = 0.01, size = 2.6, bracket.size = 0.3)
  }
  pl +
    scale_fill_manual(values = group_colors, labels = group_labels, name = NULL) +
    scale_x_discrete(labels = CAT_LABELS) +
    labs(title = title, x = NULL, y = ylab) +
    theme_Publication() +
    theme(legend.position = "none", axis.text.x = element_text(size = rel(0.6)))
}

# ---- Diversity ----------------------------------------------------------------------
div_vars <- c(richness = "Species richness", shannon = "Shannon index")
div_tests <- map_dfr(names(div_vars), ~ compare_numeric(d, .x))
div_plots <- imap(div_vars, ~ plot_numeric(d, .y, div_tests %>% filter(outcome == .y), .x, .x))
ggsave(file.path(out_dir, "diversity_boxplots.pdf"),
       ggarrange(plotlist = div_plots, ncol = 2), width = 12, height = 6.5)

# ---- Desulfovibrio abundance -----------------------------------------------------------
des_vars <- setNames(paste0(desulfo_vars, "_log10"), desulfo_vars)
des_tests <- map_dfr(des_vars, ~ compare_numeric(d, .x))
des_plots <- imap(des_vars, ~ plot_numeric(d, .x, des_tests %>% filter(outcome == .x),
                                           "log10(relative abundance, %)", desulfo_labels[[.y]]) +
                    theme(plot.title = element_text(face = "bold.italic")))
ggsave(file.path(out_dir, "desulfovibrio_abundance_boxplots.pdf"),
       ggarrange(plotlist = des_plots, ncol = 3), width = 18, height = 6.5)

# ---- Beta diversity -----------------------------------------------------------------------
# Bray-Curtis on the averaged species profiles. The PCoA is computed on all samples at once, so
# the three visits share one set of axes; the donors are drawn in every panel as the reference.
# PERMANOVA uses the same comparisons as above. For the paired ones (an arm's own baseline
# against a later visit) permutations are restricted to within a subject, which is the
# permutation equivalent of a paired test.
abund <- readRDS("data/processed/microbiome/ffit_mb_abundance.RDS")
ab <- abund[d$sample_key, , drop = FALSE]
stopifnot(identical(rownames(ab), d$sample_key))
bray <- vegdist(ab, method = "bray")
bray_m <- as.matrix(bray)

set.seed(1234)
N_PERM <- 999

#' PERMANOVA for one pair of groups, on the samples of those two groups only
permanova_pair <- function(group1, group2, paired) {
  idx <- which(d$cat %in% c(group1, group2))
  dd <- d[idx, ]
  dm <- as.dist(bray_m[idx, idx])
  grp <- droplevels(dd$cat)
  if (nlevels(grp) < 2) return(tibble(R2 = NA_real_, F = NA_real_, p = NA_real_))
  if (paired) {
    # keep only subjects seen at both visits, and permute within subject
    keep <- dd$subject %in% names(which(table(dd$subject) == 2))
    dd <- dd[keep, ]; dm <- as.dist(bray_m[idx[keep], idx[keep]]); grp <- droplevels(dd$cat)
    ctrl <- permute::how(blocks = factor(dd$subject), nperm = N_PERM)
    res <- adonis2(dm ~ grp, permutations = ctrl, by = "terms")
  } else {
    res <- adonis2(dm ~ grp, permutations = N_PERM, by = "terms")
  }
  tibble(R2 = res$R2[1], F = res$F[1], p = res$`Pr(>F)`[1])
}
beta_tests <- COMPARISONS %>%
  bind_cols(pmap_dfr(COMPARISONS, permanova_pair)) %>%
  mutate(test = if_else(paired, "PERMANOVA, permuted within subject", "PERMANOVA"),
         q_BH = p.adjust(p, "BH"))

# All three groups at each visit
beta_kw <- imap_dfr(VISIT_LABELS, function(label, v) {
  sel <- c("Donors", paste0("Autologous_", v), paste0("Donor_", v))
  idx <- which(d$cat %in% sel)
  res <- adonis2(as.dist(bray_m[idx, idx]) ~ droplevels(d$cat[idx]), permutations = N_PERM, by = "terms")
  tibble(group1 = paste(sel, collapse = " / "), group2 = NA_character_, paired = FALSE,
         R2 = res$R2[1], F = res$F[1], p = res$`Pr(>F)`[1],
         test = paste("PERMANOVA, three groups,", label), q_BH = NA_real_)
})
beta_tests <- bind_rows(beta_tests, beta_kw)
write_csv(beta_tests, file.path(out_dir, "tests_beta_diversity.csv"))
cat("\nBeta diversity (Bray-Curtis PERMANOVA):\n")
print(beta_tests %>% select(group1, group2, test, R2, p, q_BH) %>%
        mutate(across(c(R2, p, q_BH), ~ signif(.x, 3))), n = Inf)

# PCoA, donors repeated in every panel
pco <- cmdscale(bray, k = 2, eig = TRUE)
ev <- 100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0])
pc <- tibble(sample_key = rownames(ab), PCo1 = pco$points[, 1], PCo2 = pco$points[, 2]) %>%
  left_join(d %>% select(sample_key, group, visit, cat), by = "sample_key")
pc_panels <- bind_rows(
  pc %>% filter(group != "Stool donor"),
  map_dfr(names(VISITS), ~ pc %>% filter(group == "Stool donor") %>% mutate(visit = .x))
) %>% mutate(visit = factor(visit, levels = names(VISITS), labels = VISIT_LABELS))
# Annotation: the two comparisons these panels are for - the two arms against each other, and
# the donor-FMT arm against the donors it was meant to come to resemble.
ann <- imap_dfr(VISIT_LABELS, function(label, v) {
  arm_vs_arm <- beta_tests %>% filter(group1 == paste0("Autologous_", v), group2 == paste0("Donor_", v))
  don_vs_fmt <- beta_tests %>% filter(group1 == "Donors", group2 == paste0("Donor_", v))
  tibble(visit = v,
         label = sprintf("autologous vs donor FMT: p = %s\ndonors vs donor FMT: p = %s",
                         fmt_p(arm_vs_arm$p), fmt_p(don_vs_fmt$p)))
}) %>% mutate(visit = factor(visit, levels = names(VISITS), labels = VISIT_LABELS))
pcoa_plot <- ggplot(pc_panels, aes(PCo1, PCo2, colour = group, fill = group)) +
  stat_ellipse(geom = "polygon", alpha = 0.15, level = 0.95, linewidth = 0.3) +
  geom_point(size = 2.2, shape = 21, colour = "grey20", alpha = 0.9) +
  geom_text(data = ann, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = 1.03, vjust = 1.2, size = 2.6, lineheight = 1.1) +
  scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_fill_manual(values = group_colors, labels = group_labels, name = NULL) +
  facet_wrap(~ visit) +
  labs(title = "Bray-Curtis PCoA", x = sprintf("PCo1 (%.1f%%)", ev[1]),
       y = sprintf("PCo2 (%.1f%%)", ev[2])) +
  theme_Publication()
ggsave(file.path(out_dir, "beta_diversity_pcoa.pdf"), pcoa_plot, width = 13, height = 5.5,
       device = cairo_pdf)

# How far is each participant from the donors? (mean Bray-Curtis to the eight donor samples)
donor_cols <- which(d$cat == "Donors")
d$dist_to_donors <- rowMeans(bray_m[, donor_cols, drop = FALSE])
d$dist_to_donors[donor_cols] <- NA   # a donor's distance to the donors is not comparable
dist_tests <- map_dfr(seq_len(nrow(COMPARISONS)), function(i) {
  g1 <- COMPARISONS$group1[i]; g2 <- COMPARISONS$group2[i]
  if (g1 == "Donors") return(tibble())
  if (COMPARISONS$paired[i]) {
    pv <- paired_values(d, "dist_to_donors", g1, g2)
    tibble(group1 = g1, group2 = g2, test = "Wilcoxon signed-rank",
           median1 = median(pv$x), median2 = median(pv$y),
           p = suppressWarnings(wilcox.test(pv$x, pv$y, paired = TRUE, exact = FALSE)$p.value))
  } else {
    x <- d$dist_to_donors[d$cat == g1]; y <- d$dist_to_donors[d$cat == g2]
    tibble(group1 = g1, group2 = g2, test = "Wilcoxon rank-sum",
           median1 = median(x), median2 = median(y),
           p = suppressWarnings(wilcox.test(x, y, exact = FALSE)$p.value))
  }
}) %>% mutate(q_BH = p.adjust(p, "BH"))
write_csv(dist_tests, file.path(out_dir, "tests_distance_to_donors.csv"))
cat("\nBray-Curtis distance to the donors:\n")
print(dist_tests %>% mutate(across(where(is.double), ~ signif(.x, 3))), n = Inf)

dist_plot <- plot_numeric(d %>% filter(group != "Stool donor") %>% droplevels(),
                          "dist_to_donors", dist_tests,
                          "Mean Bray-Curtis distance to the donors", "Distance to the donors")
ggsave(file.path(out_dir, "beta_distance_to_donors.pdf"), dist_plot, width = 8, height = 6)

# ---- Desulfovibrio detection ---------------------------------------------------------------
# Present = detected in the averaged profile, i.e. in at least one of the stools. Baseline and
# donor values rest on up to three stools and the follow-up visits on one, so detection at
# baseline is more sensitive; the *_frac_detected columns in ffit_mb_meta.csv show how many
# baseline stools carried it.
prev_vars <- paste0(desulfo_vars, "_present")
prev_tab <- d %>% group_by(cat) %>%
  summarise(n = n(), across(all_of(prev_vars), sum), .groups = "drop") %>%
  pivot_longer(all_of(prev_vars), names_to = "taxon", values_to = "n_present") %>%
  mutate(taxon = str_remove(taxon, "_present$"), pct_present = 100 * n_present / n)

compare_presence <- function(var) {
  map_dfr(seq_len(nrow(COMPARISONS)), function(i) {
    g1 <- COMPARISONS$group1[i]; g2 <- COMPARISONS$group2[i]
    if (COMPARISONS$paired[i]) {
      pv <- paired_values(d, var, g1, g2)
      b <- sum(pv$x & !pv$y); c <- sum(!pv$x & pv$y)   # lost, gained
      p <- if (b + c == 0) 1 else binom.test(b, b + c)$p.value
      tibble(group1 = g1, group2 = g2, test = "exact McNemar",
             detail = sprintf("lost %d, gained %d of %d", b, c, length(pv$x)), p = p)
    } else {
      x <- d[[var]][d$cat == g1]; y <- d[[var]][d$cat == g2]
      tab <- table(factor(c(x, y), levels = c(FALSE, TRUE)), rep(c("g1", "g2"), c(length(x), length(y))))
      tibble(group1 = g1, group2 = g2, test = "Fisher's exact",
             detail = sprintf("%d/%d vs %d/%d", sum(x), length(x), sum(y), length(y)),
             p = fisher.test(tab)$p.value)
    }
  }) %>% mutate(outcome = var, q_BH = p.adjust(p, "BH"), .before = 1)
}
prev_tests <- map_dfr(prev_vars, compare_presence)

prev_plot <- prev_tab %>%
  mutate(group = case_when(cat == "Donors" ~ "Stool donor", str_detect(cat, "^Autologous") ~ "Autologous",
                           TRUE ~ "Donor"),
         cat = factor(cat, levels = CAT_LEVELS),
         taxon = factor(taxon, levels = desulfo_vars, labels = desulfo_labels[desulfo_vars])) %>%
  ggplot(aes(x = cat, y = pct_present, fill = group)) +
  geom_col(width = 0.7, alpha = 0.85, colour = "grey20", linewidth = 0.2) +
  geom_text(aes(label = paste0(n_present, "/", n)), vjust = -0.4, size = 3) +
  scale_fill_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_x_discrete(labels = CAT_LABELS) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25)) +
  facet_wrap(~ taxon) +
  labs(title = "Desulfovibrio detection", x = NULL, y = "Detected (% of subjects)") +
  theme_Publication() +
  theme(legend.position = "none", axis.text.x = element_text(size = rel(0.6)),
        strip.text = element_text(face = "bold.italic"))
ggsave(file.path(out_dir, "desulfovibrio_detection_barplot.pdf"), prev_plot, width = 14, height = 5.5)

# ---- Tables ----------------------------------------------------------------------------------
summ <- d %>% group_by(cat) %>%
  summarise(n = n(), across(c(richness, shannon, all_of(desulfo_vars)),
                            list(median = median, q1 = ~ quantile(.x, 0.25), q3 = ~ quantile(.x, 0.75))),
            .groups = "drop")
write_csv(summ, file.path(out_dir, "summary_by_group.csv"))
write_csv(bind_rows(div_tests, des_tests), file.path(out_dir, "tests_diversity_desulfovibrio.csv"))
write_csv(prev_tab, file.path(out_dir, "desulfovibrio_detection_table.csv"))
write_csv(prev_tests, file.path(out_dir, "tests_desulfovibrio_detection.csv"))

cat("\nDiversity and Desulfovibrio abundance tests:\n")
print(bind_rows(div_tests, des_tests) %>% select(outcome, group1, group2, test, n1, n2, p, q_BH) %>%
        mutate(across(c(p, q_BH), ~ signif(.x, 3))), n = Inf, width = Inf)
cat("\nDesulfovibrio detection:\n"); print(prev_tab %>% select(-n), n = Inf)
cat("\nWritten to", out_dir, "\n")
