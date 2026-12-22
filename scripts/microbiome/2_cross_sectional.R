# =============================================================================
# 2_cross_sectional.R - diversity and Desulfovibrio at baseline and week 6
#
# Five groups: stool donors (replicates averaged), and each arm at baseline (week 0,
# replicates averaged) and at follow-up (week 6). The donors appear once and serve as the
# reference for both visits.
#
# Tests (all two-sided, exploratory):
#   - Wilcoxon rank-sum between independent groups (arm vs arm, donors vs each arm)
#   - Wilcoxon signed-rank within an arm, baseline vs week 6, on subjects with both visits
#   - Kruskal-Wallis across donors and the two arms, at baseline and at week 6
#   - Desulfovibrio detection: Fisher's exact test between groups, exact McNemar within an arm
# BH-adjusted q-values are computed across the eight pairwise comparisons of each outcome.
#
# Input : data/processed/microbiome/ (1_datacleaning.R)
# Output: results/microbiome/2_cross_sectional/
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(ggthemes)
})
source("scripts/assets/theme_publication.R")
out_dir <- "results/microbiome/2_cross_sectional"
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
CAT_LEVELS <- c("Donors", "Autologous_BL", "Autologous_W6", "Donor_BL", "Donor_W6")
CAT_LABELS <- c(Donors = "Donors", Autologous_BL = "Autologous\nbaseline", Autologous_W6 = "Autologous\nweek 6",
                Donor_BL = "Donor FMT\nbaseline", Donor_W6 = "Donor FMT\nweek 6")

d <- meta %>%
  filter(role == "donor" | week %in% c(0, 6)) %>%
  mutate(cat = case_when(role == "donor" ~ "Donors",
                         week == 0 ~ paste0(arm, "_BL"),
                         week == 6 ~ paste0(arm, "_W6")),
         cat = factor(cat, levels = CAT_LEVELS))

# log10 abundances; the pseudocount (half the smallest non-zero value) comes from all
# participant-weeks and donors, so it is the same here as in 7_lmms.R
for (v in desulfo_vars) {
  d[[paste0(v, "_log10")]] <- log10(d[[v]] + half_min_pseudocount(meta[[v]]))
}

cat("Units per group:\n"); print(table(d$cat))

# Comparisons: unpaired between groups, paired within an arm
COMPARISONS <- tribble(
  ~group1,          ~group2,          ~paired,
  "Autologous_BL",  "Autologous_W6",  TRUE,
  "Donor_BL",       "Donor_W6",       TRUE,
  "Autologous_BL",  "Donor_BL",       FALSE,
  "Autologous_W6",  "Donor_W6",       FALSE,
  "Donors",         "Autologous_BL",  FALSE,
  "Donors",         "Donor_BL",       FALSE,
  "Donors",         "Autologous_W6",  FALSE,
  "Donors",         "Donor_W6",       FALSE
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
  kw <- map_dfr(c(BL = "baseline", W6 = "week 6"), function(visit) {
    sel <- if (visit == "baseline") c("Donors", "Autologous_BL", "Donor_BL") else c("Donors", "Autologous_W6", "Donor_W6")
    dd <- d %>% filter(cat %in% sel)
    tibble(group1 = paste(sel, collapse = " / "), group2 = NA_character_, paired = FALSE,
           n1 = nrow(dd), n2 = NA_integer_, median1 = NA_real_, median2 = NA_real_,
           test = paste("Kruskal-Wallis,", visit),
           p = kruskal.test(dd[[var]], droplevels(dd$cat))$p.value, q_BH = NA_real_)
  })
  bind_rows(pw, kw) %>% mutate(outcome = var, .before = 1)
}

#' Boxplot of the five groups, paired lines within an arm, and the pairwise p-values
plot_numeric <- function(d, var, tests, ylab, title) {
  pw <- tests %>% filter(!is.na(group2), !is.na(p))
  rng <- range(d[[var]], na.rm = TRUE); step <- diff(rng) * 0.08
  pw <- pw %>% mutate(y.position = rng[2] + step * seq_len(n()), label = paste0("p=", fmt_p(p)))
  pairs <- d %>% filter(role == "participant") %>% group_by(subject) %>% filter(n() == 2) %>% ungroup()
  ggplot(d, aes(x = cat, y = .data[[var]])) +
    geom_boxplot(aes(fill = group), outlier.shape = NA, width = 0.6, alpha = 0.8) +
    geom_line(data = pairs, aes(group = subject), colour = "grey60", linewidth = 0.3) +
    geom_point(size = 1.5, colour = "grey15", alpha = 0.8) +
    ggpubr::stat_pvalue_manual(pw, label = "label", y.position = "y.position", tip.length = 0.01,
                               size = 2.6, bracket.size = 0.3) +
    scale_fill_manual(values = group_colors, labels = group_labels, name = NULL) +
    scale_x_discrete(labels = CAT_LABELS) +
    labs(title = title, x = NULL, y = ylab,
         caption = "Wilcoxon signed-rank within arm (paired), rank-sum otherwise; unadjusted p. BH q in the tests table.") +
    theme_Publication() +
    theme(legend.position = "none")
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

# ---- Desulfovibrio detection ---------------------------------------------------------------
# Present = detected in the averaged profile, i.e. in at least one of the stools. Baseline and
# donor values rest on up to three stools and week 6 on one, so detection at baseline is more
# sensitive than at week 6; the *_frac_detected columns in ffit_mb_meta.csv show how many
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
         taxon = factor(taxon, levels = desulfo_vars, labels = desulfo_labels[desulfo_vars])) %>%
  ggplot(aes(x = cat, y = pct_present, fill = group)) +
  geom_col(width = 0.7, alpha = 0.85, colour = "grey20", linewidth = 0.2) +
  geom_text(aes(label = paste0(n_present, "/", n)), vjust = -0.4, size = 3) +
  scale_fill_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_x_discrete(labels = CAT_LABELS) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25)) +
  facet_wrap(~ taxon) +
  labs(title = "Desulfovibrio detection", x = NULL, y = "Detected (% of subjects)",
       caption = "Baseline and donors: detected in at least one of up to three stools; week 6: one stool.") +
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
