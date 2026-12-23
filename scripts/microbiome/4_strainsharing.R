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
source("scripts/assets/palettes.R")
out_dir <- "results/microbiome/strainsharing"
arm_levels <- c("Autologous", "Donor")   # Autologous is the reference arm
group_colors <- GROUP_COLORS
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
         id_b = if_else(flip, d$id1, d$id2), week_b = if_else(flip, d$week1, d$week2),
         type_a = if_else(flip, d$type2, d$type1), type_b = if_else(flip, d$type1, d$type2))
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
                baseline = "Own baseline", background = "Unrelated donors")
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
       x = "Week", y = "Strain sharing rate (shared / comparable SGBs)") +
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

# Participant x donor heatmap: the assignment, and that autologous participants match no donor.
# Pooled over weeks 1-6, and separately for weeks 1 and 2.
plot_part_donor <- function(d, title) {
  hm <- d %>%
    mutate(subject = factor(subject, levels = names(sort(arm_of))),
           assigned = donor == donor_of[as.character(subject)] & !is.na(donor_of[as.character(subject)]),
           arm = arm_of[as.character(subject)])
  ggplot(hm, aes(donor, subject, fill = rate)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_point(data = hm %>% filter(assigned), shape = 4, size = 2.2, stroke = 0.9, colour = "grey10") +
    scale_fill_gradient(low = SHARING_LOW, high = SHARING_HIGH, name = "Sharing rate", limits = c(0, 1)) +
    facet_grid(arm ~ ., scales = "free_y", space = "free_y",
               labeller = as_labeller(group_labels)) +
    labs(title = title, x = "Donor", y = NULL) +
    theme_Publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right",
          legend.direction = "vertical", legend.key.size = unit(0.5, "cm"))
}
p_hm <- plot_part_donor(part_donor, "Strain sharing between participants (weeks 1-6) and each donor")
ggsave(file.path(out_dir, "participant_donor_heatmap.pdf"), p_hm, width = 8, height = 9)
for (w in 1:2) {
  d_w <- oriented(pairs, "participant", "donor") %>% filter(week_a == w) %>%
    rate_of(subject = id_a, donor = id_b)
  p_w <- plot_part_donor(d_w, sprintf("Strain sharing between participants (week %d) and each donor", w))
  ggsave(file.path(out_dir, sprintf("participant_donor_heatmap_week%d.pdf", w)), p_w,
         width = 8, height = 9)
}

# ---- Which species are shared most between donor-recipient pairs -------------------------------
# Per SGB, the sharing rate over the matched participant-donor pairs after FMT (one observation
# per participant-week x donor stool), next to the unrelated participant-donor pairs of the same
# SGB. The second is the floor: a species whose strain looks the same in unrelated people (little
# within-species diversity, or too few markers to tell strains apart) scores high in both columns
# and says nothing about engraftment, so what to read is the gap between the two.
MIN_OBS_SGB <- 20   # comparable observations in the matched pairs before an SGB is reported
TOP_N_SGB <- 25

#' Species label: underscores out, unnamed GGB/SGB bins marked, SGB kept where a name repeats
species_label <- function(tax, sgb) {
  lab <- if_else(is.na(tax), sgb, str_replace_all(tax, "_", " "))
  lab <- if_else(str_detect(lab, "^(GGB|SGB)"), paste("unnamed", sgb), lab)
  if_else(ave(lab, lab, FUN = length) > 1, paste(lab, sgb), lab)
}

sgb_sharing <- pd %>%
  filter(week_a > 0, arm_of[id_a] == "Donor") %>%
  mutate(pair = if_else(assigned, "matched", "unrelated")) %>%
  group_by(SGB, pair) %>%
  summarise(n_obs = n(), n_shared = sum(shared), n_subjects = n_distinct(id_a),
            rate = n_shared / n_obs, .groups = "drop") %>%
  pivot_wider(names_from = pair, values_from = c(n_obs, n_shared, n_subjects, rate)) %>%
  left_join(thr, by = "SGB") %>%
  filter(!is.na(n_obs_matched), n_obs_matched >= MIN_OBS_SGB) %>%
  mutate(excess = rate_matched - rate_unrelated,
         species = species_label(taxonomy, SGB)) %>%
  arrange(desc(rate_matched))
write_csv(sgb_sharing, file.path(out_dir, "sgb_sharing_donor_recipient.csv"))

cat("\nStrains shared most between matched donor-recipient pairs (donor arm, weeks 1-6):\n")
print(sgb_sharing %>% head(15) %>%
        select(species, n_subjects_matched, n_obs_matched, rate_matched, rate_unrelated, excess) %>%
        mutate(across(where(is.double), ~ round(.x, 3))), n = Inf)

top_sgb <- sgb_sharing %>% head(TOP_N_SGB) %>%
  mutate(species = fct_reorder(species, rate_matched))
p_sgb <- ggplot(top_sgb, aes(y = species)) +
  geom_segment(aes(x = rate_unrelated, xend = rate_matched, yend = species),
               colour = "grey70", linewidth = 0.6) +
  geom_point(aes(x = rate_unrelated, colour = "Unrelated donors"), size = 2.2) +
  geom_point(aes(x = rate_matched, colour = "Assigned donor"), size = 2.6) +
  # Participants behind the assigned-donor rate, in a column right of the panel
  geom_text(aes(x = 1.12, label = n_subjects_matched), hjust = 0.5, size = 3, colour = "grey20") +
  annotate("text", x = 1.12, y = TOP_N_SGB + 0.9, label = "Recipients", vjust = 0,
           size = 3, fontface = "bold", lineheight = 0.9) +
  scale_colour_manual(values = c("Assigned donor" = unname(ARM_COLORS["Donor"]),
                                 "Unrelated donors" = DONOR_COLOR),
                      breaks = c("Assigned donor", "Unrelated donors"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 1, 0.25)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(1, TOP_N_SGB), clip = "off") +
  labs(title = sprintf("The %d species shared most between donor-recipient pairs", TOP_N_SGB),
       x = "Strain sharing rate", y = NULL) +
  theme_Publication() +
  theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey92"),
        plot.title = element_text(margin = margin(b = 22)),
        plot.margin = margin(t = 5, r = 60, b = 5, l = 5))
ggsave(file.path(out_dir, "sgb_sharing_donor_recipient.pdf"), p_sgb,
       width = 9, height = 8, device = cairo_pdf)

# ---- Source stool vs the two material preparations ------------------------------------------
# Each FMT material was sequenced twice: homogenized (HM) and undiluted (UD). The source of a
# material is the stool it was made from: the assigned donor in the donor arm, and the
# participant's own week-0 stools in the autologous arm. Per material, pooled over the source's
# replicate stools:
#   Source vs HM, Source vs UD  does each preparation carry the source's strains?
#   HM vs UD                    do the two preparations carry the same strains?
# The question is whether the preparation matters, so the one test is Source vs HM against
# Source vs UD, paired per material within each arm. HM vs UD is a different quantity (two
# preparations, not source and preparation) and is shown for reference, not tested against them.
PREP_LEVELS <- c("Source vs HM", "Source vs UD", "HM vs UD")
mat_arm <- setNames(assignment$arm, assignment$material)
mat_donor_assigned <- setNames(if_else(assignment$arm == "Donor", assignment$assigned_donor,
                                       NA_character_), assignment$material)

prep_vs_donor <- oriented(pairs, "FMT", "donor") %>%
  filter(!is.na(mat_donor_assigned[id_a]), id_b == mat_donor_assigned[id_a]) %>%
  rate_of(material = id_a, prep = type_a)
# Autologous: the material FM### against the same participant's week-0 stools (FF###)
prep_vs_self <- oriented(pairs, "FMT", "participant") %>%
  filter(mat_arm[id_a] == "Autologous", week_b == 0, str_sub(id_a, 3) == str_sub(id_b, 3)) %>%
  rate_of(material = id_a, prep = type_a)
prep_vs_source <- bind_rows(prep_vs_donor, prep_vs_self) %>%
  mutate(comparison = paste("Source vs", prep))

prep_vs_prep <- oriented(pairs, "FMT", "FMT") %>%
  filter(id_a == id_b, type_a != type_b) %>%
  rate_of(material = id_a) %>%
  mutate(comparison = "HM vs UD")

prep <- bind_rows(prep_vs_source, prep_vs_prep) %>%
  mutate(arm = factor(mat_arm[material], levels = arm_levels),
         comparison = factor(comparison, levels = PREP_LEVELS))
stopifnot(!anyNA(prep$arm), !anyNA(prep$comparison))
write_csv(prep %>% select(material, arm, comparison, prep, n_sgb, n_shared, rate),
          file.path(out_dir, "material_preparation_sharing.csv"))

cat("\nSource stool vs material preparation (median [IQR] sharing rate):\n")
print(prep %>% group_by(arm, comparison) %>%
        summarise(n_materials = n(), median_n_sgb = median(n_sgb), median = median(rate),
                  q1 = quantile(rate, 0.25), q3 = quantile(rate, 0.75), .groups = "drop") %>%
        mutate(across(where(is.double), ~ round(.x, 3))))

prep_tests <- prep %>% filter(comparison != "HM vs UD") %>%
  select(material, arm, comparison, rate) %>%
  pivot_wider(names_from = comparison, values_from = rate) %>%
  filter(!is.na(`Source vs HM`), !is.na(`Source vs UD`)) %>%
  group_by(arm) %>%
  summarise(group1 = "Source vs HM", group2 = "Source vs UD", n = n(),
            median_diff = median(`Source vs HM` - `Source vs UD`),
            p = if (n() >= 3) wilcox.test(`Source vs HM`, `Source vs UD`, paired = TRUE,
                                          exact = FALSE)$p.value else NA_real_,
            .groups = "drop")
write_csv(prep_tests, file.path(out_dir, "material_preparation_tests.csv"))
cat("\nSource vs HM against Source vs UD, per arm (Wilcoxon signed rank):\n")
print(prep_tests %>% mutate(median_diff = round(median_diff, 3), p = fmt_p(p)))

# Bracket only where p < 0.05
prep_sig <- prep_tests %>% filter(!is.na(p), p < 0.05) %>%
  mutate(y.position = 1.02, label = paste0("p=", fmt_p(p)))
p_prep <- ggplot(prep, aes(comparison, rate, colour = arm)) +
  geom_boxplot(aes(fill = arm), outlier.shape = NA, width = 0.55, alpha = 0.15, linewidth = 0.4) +
  geom_jitter(width = 0.08, height = 0, size = 1.8, alpha = 0.9)
if (nrow(prep_sig) > 0) {
  p_prep <- p_prep + ggpubr::stat_pvalue_manual(prep_sig, label = "label", y.position = "y.position",
                                                tip.length = 0.01, size = 2.6, bracket.size = 0.3)
}
p_prep <- p_prep +
  scale_colour_manual(values = group_colors, guide = "none") +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_y_continuous(breaks = seq(0, 1, 0.1), expand = expansion(mult = c(0.04, 0.04))) +
  facet_wrap(~ arm, labeller = as_labeller(group_labels)) +
  labs(title = "Source stool and the two preparations of the FMT material",
       x = NULL, y = "Strain sharing rate") +
  theme_Publication()
ggsave(file.path(out_dir, "material_preparation_sharing.pdf"), p_prep, width = 8, height = 5)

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
# ORIGIN_COLORS comes from scripts/assets/palettes.R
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
       x = "Week", y = "% of comparable SGBs") +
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
