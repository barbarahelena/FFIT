# =============================================================================
# 4_strainsharing.R - strain sharing between donors, FMT material and participants over time
#
# Input (data/microbiome/, from the StrainFlow run in run_pipelines/launch_strainflow.sh):
#   strainsharing_merged.csv  one row per pair of samples, one column per SGB:
#                             TRUE/FALSE if the two samples carry the same strain, NA if the SGB
#                             could not be compared (too little marker coverage in one of them)
#   thresholds_merged.csv     per-SGB distance threshold and taxonomy
#   FFIT_sg_metadata.RDS      sample roles, weeks and replicates
# and data/processed/ffit_covariates.csv for the treatment arm.
#
# Sharing rate: of the SGBs that can be compared between two samples, the fraction carrying the
# same strain. Where a side has replicates (donor B1-B3, material UD/HM, participant week 0
# B1-B3), the counts are pooled over all replicate pairs, so the rate is the average over those
# comparisons rather than "shared in at least one", which would make week 0 more sensitive than
# the single-stool weeks.
#
# Each participant-week is compared with four reference sets:
#   material    the FMT material this participant received (FM###; donor stool in the donor arm,
#               their own stool in the autologous arm)
#   donor       the assigned donor's own stools (donor arm only)
#   baseline    the participant's own week-0 stools (strain retention)
#   background  the stools of the donors this participant did NOT receive (how much sharing
#               shows up between unrelated people, i.e. the floor of the measure)
#
# Donor assignment is not recorded in the sample sheet, so it is derived here and written to
# donor_assignment.csv: each FMT material matches exactly one donor far above any other, and the
# participants' post-FMT samples give the same answer (and cover FF007, who has no material
# sample). Autologous material matches the participant's own baseline and no donor, which is the
# check that the derivation is right.
#
# Output: results/microbiome/strainsharing/
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(ggthemes)
  library(lme4)
})
source("scripts/assets/theme_publication.R")
out_dir <- "results/microbiome/strainsharing"
arm_levels <- c("Autologous", "Donor")   # Autologous is the reference arm
# Arm colours as in scripts/fructose_modelling/03_group_summary_shared_kel.R; donors from the
# same ColorBrewer Dark2 palette
group_colors <- c("Stool donor" = "#7570b3", Autologous = "#1b9e77", Donor = "#d95f02")
group_labels <- c("Stool donor" = "Donors", Autologous = "Autologous FMT", Donor = "Donor FMT")
fmt_p <- function(p) ifelse(is.na(p), "n/a", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
# A donor is called assigned when its sharing with the material is this much above the runner-up
MIN_MARGIN <- 0.3
WEEKS <- 0:6
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Read ------------------------------------------------------------------------------
ss <- read_csv2("data/microbiome/strainsharing_merged.csv", show_col_types = FALSE, progress = FALSE)
thr <- read_csv2("data/microbiome/thresholds_merged.csv", show_col_types = FALSE, progress = FALSE) %>%
  transmute(SGB, taxonomy)
meta <- readRDS("data/microbiome/FFIT_sg_metadata.RDS") %>%
  transmute(SampleID, id = ID, role = SampleRole, week = Week, type = SampleType_raw)
cov <- read_csv("data/processed/ffit_covariates.csv", show_col_types = FALSE) %>%
  distinct(subject_id, arm = group) %>% transmute(num = str_remove(subject_id, "^F"), arm)

# One row per sample pair and SGB that could be compared
pairs <- ss %>%
  pivot_longer(starts_with("sharing_"), names_to = "SGB", values_to = "shared") %>%
  filter(!is.na(shared)) %>%
  mutate(SGB = str_remove(SGB, "^sharing_t__")) %>%
  left_join(meta, by = c("sampleid_1" = "SampleID")) %>%
  rename(id1 = id, role1 = role, week1 = week, type1 = type) %>%
  left_join(meta, by = c("sampleid_2" = "SampleID")) %>%
  rename(id2 = id, role2 = role, week2 = week, type2 = type)
cat("Comparable sample-pair x SGB observations:", nrow(pairs), "\n")

#' Put the pair in a fixed order: `a` is the side with role `role_a`, `b` the other side.
oriented <- function(d, role_a, role_b) {
  keep <- (d$role1 == role_a & d$role2 == role_b) | (d$role1 == role_b & d$role2 == role_a)
  d <- d[keep, , drop = FALSE]
  flip <- d$role1 == role_b
  tibble(SGB = d$SGB, shared = d$shared,
         id_a = if_else(flip, d$id2, d$id1), week_a = if_else(flip, d$week2, d$week1),
         id_b = if_else(flip, d$id1, d$id2), week_b = if_else(flip, d$week1, d$week2))
}
#' Pooled sharing rate over replicate pairs
rate_of <- function(d, ...) d %>% group_by(...) %>%
  summarise(n_sgb = n(), n_shared = sum(shared), rate = n_shared / n_sgb, .groups = "drop")

# ---- Donor assignment ----------------------------------------------------------------------
mat_donor <- oriented(pairs, "FMT", "donor") %>% rate_of(material = id_a, donor = id_b)
assign_mat <- mat_donor %>% group_by(material) %>% arrange(desc(rate), .by_group = TRUE) %>%
  summarise(donor = first(donor), top_rate = first(rate), runner_up = nth(rate, 2), .groups = "drop") %>%
  mutate(margin = top_rate - runner_up, assigned = margin >= MIN_MARGIN,
         num = str_remove(material, "^FM"))

# The same from the participants' own post-FMT samples: covers FF007, who has no material sample
part_donor <- oriented(pairs, "participant", "donor") %>% filter(week_a > 0) %>%
  rate_of(subject = id_a, donor = id_b)
assign_part <- part_donor %>% group_by(subject) %>% arrange(desc(rate), .by_group = TRUE) %>%
  summarise(donor_from_samples = first(donor), rate_from_samples = first(rate),
            runner_up_from_samples = nth(rate, 2), .groups = "drop") %>%
  mutate(num = str_remove(subject, "^FF"),
         margin_from_samples = rate_from_samples - runner_up_from_samples)

assignment <- cov %>%
  left_join(assign_mat %>% select(num, material, donor_from_material = donor,
                                  rate_from_material = top_rate, margin_from_material = margin,
                                  assigned_from_material = assigned), by = "num") %>%
  left_join(assign_part %>% select(num, donor_from_samples, rate_from_samples,
                                   margin_from_samples), by = "num") %>%
  mutate(subject = paste0("FF", num),
         assigned_donor = case_when(
           arm != "Donor" ~ NA_character_,
           !is.na(assigned_from_material) & assigned_from_material ~ donor_from_material,
           margin_from_samples >= MIN_MARGIN / 2 ~ donor_from_samples,   # FF007: no material sample
           TRUE ~ NA_character_),
         source = case_when(arm != "Donor" ~ "autologous: no donor",
                            !is.na(assigned_from_material) & assigned_from_material ~ "FMT material",
                            !is.na(assigned_donor) ~ "post-FMT samples",
                            TRUE ~ "UNRESOLVED")) %>%
  select(subject, arm, assigned_donor, source, everything(), -num)
write_csv(assignment, file.path(out_dir, "donor_assignment.csv"))

cat("\nDonor assignment:\n")
print(assignment %>% select(subject, arm, assigned_donor, source, rate_from_material,
                            margin_from_material, rate_from_samples) %>%
        mutate(across(where(is.double), ~ round(.x, 3))), n = Inf)
# Checks: every donor-arm participant has a donor, and no autologous material matches a donor
stopifnot(all(!is.na(assignment$assigned_donor[assignment$arm == "Donor"])))
auto_max <- assignment %>% filter(arm == "Autologous") %>% pull(rate_from_material)
cat("\nHighest donor match for autologous material (should be low):", round(max(auto_max, na.rm = TRUE), 3), "\n")
if (max(auto_max, na.rm = TRUE) > 0.3) warning("An autologous participant's material matches a donor.")

donor_of <- setNames(assignment$assigned_donor, assignment$subject)
arm_of   <- setNames(assignment$arm, assignment$subject)
all_donors <- sort(unique(meta$id[meta$role == "donor"]))
cat("Donors used:", paste(sort(unique(na.omit(donor_of))), collapse = ", "),
    "| not used:", paste(setdiff(all_donors, donor_of), collapse = ", "), "\n")

# ---- Sharing rate per participant-week against each reference set --------------------------------
# material: the participant's own FM### (FM012 is the material given to FF012)
material <- oriented(pairs, "participant", "FMT") %>%
  filter(str_sub(id_a, 3) == str_sub(id_b, 3)) %>%
  rate_of(subject = id_a, week = week_a) %>% mutate(reference = "material")

# donor (assigned) and background (the other donors)
pd <- oriented(pairs, "participant", "donor") %>%
  mutate(assigned = id_b == donor_of[id_a] & !is.na(donor_of[id_a]))
donor_ref <- pd %>% filter(assigned) %>% rate_of(subject = id_a, week = week_a) %>%
  mutate(reference = "donor")
background <- pd %>% filter(!assigned) %>% rate_of(subject = id_a, week = week_a) %>%
  mutate(reference = "background")

# baseline: the participant's own week-0 stools
baseline <- oriented(pairs, "participant", "participant") %>%
  filter(id_a == id_b, pmin(week_a, week_b) == 0, pmax(week_a, week_b) > 0) %>%
  transmute(SGB, shared, subject = id_a, week = pmax(week_a, week_b)) %>%
  rate_of(subject, week) %>% mutate(reference = "baseline")

REF_LEVELS <- c("material", "donor", "baseline", "background")
REF_LABELS <- c(material = "Administered material", donor = "Assigned donor",
                baseline = "Own baseline (retention)", background = "Unrelated donors")
shares <- bind_rows(material, donor_ref, baseline, background) %>%
  mutate(arm = factor(arm_of[subject], levels = arm_levels),
         reference = factor(reference, levels = REF_LEVELS),
         week_f = factor(week, levels = WEEKS))
stopifnot(!anyNA(shares$arm))
write_csv(shares, file.path(out_dir, "sharing_rates.csv"))

cat("\nSharing rate per reference set (participant-weeks, median [IQR]):\n")
print(shares %>% group_by(reference, arm) %>%
        summarise(n = n(), median_n_sgb = median(n_sgb),
                  median = median(rate), q1 = quantile(rate, .25), q3 = quantile(rate, .75),
                  .groups = "drop") %>% mutate(across(where(is.double), ~ round(.x, 3))), n = Inf)

# ---- Check: sharing with the assigned donor before FMT -------------------------------------------
# At week 0 a participant has not had the transplant yet, so sharing with their assigned donor
# should sit at the unrelated-donor floor. A participant well above it either already carried
# that donor's strains or has a sample that is not what its label says, so flag rather than drop.
pre_fmt <- shares %>% filter(arm == "Donor", week == 0, reference %in% c("donor", "background")) %>%
  select(subject, reference, n_sgb, rate) %>%
  pivot_wider(names_from = reference, values_from = c(rate, n_sgb)) %>%
  mutate(flagged = rate_donor > 0.2) %>% arrange(desc(rate_donor))
write_csv(pre_fmt, file.path(out_dir, "pre_fmt_donor_sharing_check.csv"))
cat("\nWeek-0 (pre-FMT) sharing with the assigned donor, donor arm:\n")
print(pre_fmt %>% mutate(across(starts_with("rate_"), ~ round(.x, 3))), n = Inf)
if (any(pre_fmt$flagged)) {
  warning("Pre-FMT sharing with the assigned donor is high for: ",
          paste(pre_fmt$subject[pre_fmt$flagged], collapse = ", "),
          ". Check these samples before reading their engraftment (pre_fmt_donor_sharing_check.csv).")
}

# ---- Models ------------------------------------------------------------------------------------
# Binomial GLMM on the shared / comparable counts, so weeks with few comparable SGBs weigh less.
fit_glmm <- function(d, formula) {
  tryCatch(suppressMessages(suppressWarnings(
    glmer(formula, data = d, family = binomial,
          control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))))),
    error = function(e) NULL)
}
tidy_glmm <- function(fit, label) {
  if (is.null(fit)) return(tibble(model = label, term = NA_character_, estimate = NA_real_, p = NA_real_))
  co <- summary(fit)$coefficients
  tibble(model = label, term = rownames(co), estimate = co[, "Estimate"],
         se = co[, "Std. Error"], p = co[, "Pr(>|z|)"])
}

# 1. Administered material, both arms: does the arm difference change over the weeks after FMT?
d_mat <- shares %>% filter(reference == "material", week > 0) %>%
  mutate(n_other = n_sgb - n_shared)
m_mat <- fit_glmm(d_mat, cbind(n_shared, n_other) ~ arm * week_f + (1 | subject))
# 2. Retention of own baseline strains, both arms
d_base <- shares %>% filter(reference == "baseline") %>% mutate(n_other = n_sgb - n_shared)
m_base <- fit_glmm(d_base, cbind(n_shared, n_other) ~ arm * week_f + (1 | subject))
# 3. Assigned donor vs unrelated donors in the donor arm: is sharing above the background floor,
#    and does it change over the weeks?
d_don <- shares %>% filter(arm == "Donor", week > 0, reference %in% c("donor", "background")) %>%
  mutate(n_other = n_sgb - n_shared, reference = factor(reference, levels = c("background", "donor")))
m_don <- fit_glmm(d_don, cbind(n_shared, n_other) ~ reference * week_f + (1 | subject))

models <- bind_rows(tidy_glmm(m_mat, "material ~ arm * week"),
                    tidy_glmm(m_base, "baseline retention ~ arm * week"),
                    tidy_glmm(m_don, "donor vs background (donor arm) ~ reference * week"))
write_csv(models, file.path(out_dir, "glmm_coefficients.csv"))
cat("\nGLMM terms (log odds):\n")
print(models %>% filter(!str_detect(term, "^\\(Intercept\\)")) %>%
        mutate(across(c(estimate, se), ~ round(.x, 2)), p = signif(p, 3)), n = Inf)

# Arm difference per week in sharing with the administered material (Wilcoxon per week)
week_tests <- shares %>% filter(reference == "material", week > 0) %>%
  group_by(week) %>%
  summarise(median_autologous = median(rate[arm == "Autologous"]),
            median_donor = median(rate[arm == "Donor"]),
            p = suppressWarnings(wilcox.test(rate ~ arm, exact = FALSE)$p.value), .groups = "drop") %>%
  mutate(q_BH = p.adjust(p, "BH"))
write_csv(week_tests, file.path(out_dir, "material_sharing_per_week_tests.csv"))
cat("\nSharing with the administered material, per week:\n")
print(week_tests %>% mutate(across(where(is.double), ~ signif(.x, 3))))

# ---- Plots ---------------------------------------------------------------------------------------
msd <- shares %>% group_by(reference, arm, week) %>%
  summarise(mean = mean(rate), se = sd(rate) / sqrt(n()), .groups = "drop")
p_time <- ggplot(msd, aes(week, mean, colour = arm, group = arm)) +
  geom_jitter(data = shares, aes(y = rate), width = 0.12, height = 0, size = 0.8, alpha = 0.45) +
  geom_line(linewidth = 0.8) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_x_continuous(breaks = WEEKS) +
  scale_y_continuous(limits = c(0, 1)) +
  facet_wrap(~ reference, labeller = as_labeller(REF_LABELS)) +
  labs(title = "Strain sharing over time",
       x = "Week", y = "Strain sharing rate (shared / comparable SGBs)",
       caption = "Mean \u00b1 SE per arm; points are participant-weeks. Week 0 is before FMT.") +
  theme_Publication()
ggsave(file.path(out_dir, "sharing_over_time.pdf"), p_time, width = 11, height = 8, device = cairo_pdf)

# Per-participant trajectories against the administered material
p_ind <- shares %>% filter(reference == "material") %>%
  ggplot(aes(week, rate, colour = arm, group = subject)) +
  geom_line(linewidth = 0.5, alpha = 0.8) + geom_point(size = 1) +
  scale_colour_manual(values = group_colors, labels = group_labels, name = NULL) +
  scale_x_continuous(breaks = WEEKS) + scale_y_continuous(limits = c(0, 1)) +
  facet_wrap(~ arm, labeller = as_labeller(group_labels)) +
  labs(title = "Sharing with the administered material, per participant",
       x = "Week", y = "Strain sharing rate") +
  theme_Publication()
ggsave(file.path(out_dir, "sharing_material_per_participant.pdf"), p_ind, width = 10, height = 5)

# Participant x donor heatmap: the assignment, and that autologous participants match no donor
hm <- part_donor %>%
  mutate(subject = factor(subject, levels = names(sort(arm_of))),
         assigned = donor == donor_of[as.character(subject)] & !is.na(donor_of[as.character(subject)]),
         arm = arm_of[as.character(subject)])
p_hm <- ggplot(hm, aes(donor, subject, fill = rate)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_point(data = hm %>% filter(assigned), shape = 4, size = 2.2, stroke = 0.9, colour = "grey10") +
  scale_fill_gradient(low = "#f7f7f7", high = "#d95f02", name = "Sharing rate", limits = c(0, 1)) +
  facet_grid(arm ~ ., scales = "free_y", space = "free_y",
             labeller = as_labeller(group_labels)) +
  labs(title = "Strain sharing between participants (weeks 1-6) and each donor",
       x = "Donor", y = NULL, caption = "x marks the assigned donor (see donor_assignment.csv).") +
  theme_Publication() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right",
        legend.direction = "vertical", legend.key.size = unit(0.5, "cm"))
ggsave(file.path(out_dir, "participant_donor_heatmap.pdf"), p_hm, width = 8, height = 9)

# ---- Where each strain came from (donor arm) ---------------------------------------------------------
# For each participant-week and SGB that can be compared with both the material and the
# participant's own baseline: is the strain the one in the material, the one they already had,
# the same in both, or neither?
mat_sgb <- oriented(pairs, "participant", "FMT") %>%
  filter(str_sub(id_a, 3) == str_sub(id_b, 3)) %>%
  group_by(subject = id_a, week = week_a, SGB) %>%
  summarise(in_material = mean(shared) > 0.5, .groups = "drop")
base_sgb <- oriented(pairs, "participant", "participant") %>%
  filter(id_a == id_b, pmin(week_a, week_b) == 0, pmax(week_a, week_b) > 0) %>%
  transmute(SGB, shared, subject = id_a, week = pmax(week_a, week_b)) %>%
  group_by(subject, week, SGB) %>%
  summarise(in_baseline = mean(shared) > 0.5, .groups = "drop")

origin <- inner_join(mat_sgb, base_sgb, by = c("subject", "week", "SGB")) %>%
  mutate(origin = case_when(in_material & !in_baseline ~ "From the material only",
                            !in_material & in_baseline ~ "Already present at baseline",
                            in_material & in_baseline ~ "Both (same strain in each)",
                            TRUE ~ "Neither"),
         arm = factor(arm_of[subject], levels = arm_levels)) %>%
  left_join(thr, by = "SGB")
write_csv(origin, file.path(out_dir, "strain_origin_per_sgb.csv"))

ORIGIN_LEVELS <- c("From the material only", "Both (same strain in each)",
                   "Already present at baseline", "Neither")
ORIGIN_COLORS <- c("From the material only" = "#d95f02", "Both (same strain in each)" = "#7570b3",
                   "Already present at baseline" = "#1b9e77", "Neither" = "grey80")
origin_summary <- origin %>% group_by(arm, week, subject) %>%
  mutate(n_sgb = n()) %>% group_by(arm, week, origin) %>%
  summarise(n = n(), .groups = "drop") %>% group_by(arm, week) %>%
  mutate(pct = 100 * n / sum(n), origin = factor(origin, levels = ORIGIN_LEVELS)) %>% ungroup()
write_csv(origin_summary, file.path(out_dir, "strain_origin_summary.csv"))

p_origin <- ggplot(origin_summary, aes(factor(week), pct, fill = origin)) +
  geom_col(width = 0.8, colour = "grey30", linewidth = 0.2) +
  scale_fill_manual(values = ORIGIN_COLORS, name = NULL) +
  facet_wrap(~ arm, labeller = as_labeller(group_labels)) +
  labs(title = "Where each participant's strains came from",
       x = "Week", y = "% of comparable SGBs",
       caption = paste("SGBs comparable with both the administered material and the participant's",
                       "own baseline. In the autologous arm the material is their own stool, so",
                       "'from the material only' is not engraftment there.")) +
  theme_Publication() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "strain_origin.pdf"), p_origin, width = 11, height = 6, device = cairo_pdf)

cat("\nStrain origin, % of comparable SGBs:\n")
print(origin_summary %>% select(arm, week, origin, pct) %>%
        mutate(pct = round(pct, 1)) %>% pivot_wider(names_from = origin, values_from = pct), n = Inf)

# Which species engraft most often in the donor arm (weeks 1-6)
engraft_sp <- origin %>% filter(arm == "Donor", week > 0, !is.na(taxonomy)) %>%
  group_by(taxonomy) %>%
  summarise(n_obs = n(), n_from_material = sum(origin == "From the material only"),
            pct_from_material = 100 * n_from_material / n_obs, .groups = "drop") %>%
  filter(n_obs >= 10) %>% arrange(desc(pct_from_material))
write_csv(engraft_sp, file.path(out_dir, "engrafting_species_donor_arm.csv"))
cat("\nSpecies most often found as the material's strain and not the participant's own (donor arm):\n")
print(engraft_sp %>% head(15) %>% mutate(pct_from_material = round(pct_from_material, 1)))

cat("\nWritten to", out_dir, "\n")
