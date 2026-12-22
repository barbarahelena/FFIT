# =============================================================================
# 1_datacleaning.R - FFIT shotgun metagenomics: analysis-ready tables
#
# Input  (data/microbiome/, from run_pipelines/FFIT_microbiome_datapreprocessing_21082026.R):
#   FFIT_sg_abundance.RDS   MetaPhlAn species, samples x species, proportions summing to 1
#   FFIT_sg_metadata.RDS    sample roles, weeks and replicates parsed from the sample IDs
# and data/processed/ffit_covariates.csv (fructose 01_clean_data.R) for treatment arm and sex.
#
# Output (data/processed/microbiome/):
#   ffit_mb_meta.csv          one row per participant-week and one per donor: arm, sex, week,
#                             number of stool replicates, richness, Shannon, Desulfovibrio
#   ffit_mb_abundance.RDS     % relative abundance, rows matching ffit_mb_meta.csv
#   ffit_mb_replicates.csv    per-sample diversity and Desulfovibrio before averaging (QC)
#.  MISSING: donor-recipient combinations (now estimated in 4_strainsharing.R)
# Averaging of replicates: participants gave up to three stools at week 0 (B1-B3) and donors two
# or three (B1-B3). Richness and Shannon are computed on each stool and then averaged; the
# relative abundances are averaged separately. Computing diversity on the averaged profile
# would count every species seen in any of the three stools and so inflate baseline richness
# against the single-stool follow-up weeks. FMT material (FM..., UD/HM) is not used here.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
})
raw_dir  <- "data/microbiome"
proc_dir <- "data/processed/microbiome"
group_levels <- c("Stool donor", "Autologous", "Donor")   # row order of the output
desulfo_species <- c("Desulfovibrio_piger", "Desulfovibrio_fairfieldensis")
desulfo_vars    <- c(desulfo_species, "Desulfovibrio_total")   # total: sum of the two

# Detection floor, in % relative abundance: below this a species counts as absent in the
# abundance table. MetaPhlAn reports trace values that track sequencing depth more than biology:
# about 15% of all detections, holding well under 1% of the abundance. It does not apply to
# richness and Shannon, which are counted on the raw profiles.
DETECTION_FLOOR <- 0.01
# Species kept for the per-species tests (3_lmms.R): detected in more than this fraction of the
# participants' baseline samples.
PREVALENCE_MIN <- 0.20

# Samples left out of the longitudinal analysis (3_lmms.R), with the reason. They are kept in
# the cleaned tables and flagged, so 2_cross_sectional.R and 4_strainsharing.R still see them;
# drop the flag here to put one back.
#
# FF001_WK0: this stool already shares 0.68 of its strains with FF001's donor (DS008), the same
# level as their post-FMT stools, while every other donor-arm participant sits at the
# unrelated-donor floor (<= 0.15) before FMT. It matches FF001's own later stools more closely
# than it matches DS008, so it is FF001's own faeces, not a mislabelled donor sample: it looks
# like a stool passed after the transplant and labelled week 0. See 4_strainsharing.R and
# results/microbiome/strainsharing/pre_fmt_donor_sharing_check.csv.
EXCLUDE_LONGITUDINAL <- c(
  FF001_WK0 = "carries donor strains at post-FMT level; not a pre-FMT sample"
)
dir.create(proc_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Read --------------------------------------------------------------------
ab   <- readRDS(file.path(raw_dir, "FFIT_sg_abundance.RDS"))
meta <- readRDS(file.path(raw_dir, "FFIT_sg_metadata.RDS"))
stopifnot(identical(rownames(ab), meta$SampleID), all(abs(rowSums(ab) - 1) < 1e-6))
ab <- ab * 100   # proportions -> %
ab_raw <- ab     # no floor: richness, Shannon and Desulfovibrio are read from this

# The floor is applied to each stool, before anything is averaged, and the sample renormalised
# to 100%. Two sets of outcomes stay on the raw profiles. Richness and Shannon, because richness
# is the count of species detected, so a floor would not clean that outcome up, it would redefine
# it. And Desulfovibrio, because it is a pre-specified target that sits near the floor: flooring
# it would throw away a third of its detections and turn an abundance question into a
# detection-limit one.
n_det_before <- sum(ab > 0); abundance_before <- sum(ab)
ab[ab < DETECTION_FLOOR] <- 0
abundance_dropped <- 100 * (1 - sum(ab) / abundance_before)
ab <- sweep(ab, 1, rowSums(ab), "/") * 100
cat(sprintf("Detection floor %.2f%%: %.1f%% of detections dropped, holding %.2f%% of the abundance.\n",
            DETECTION_FLOOR, 100 * (1 - sum(ab > 0) / n_det_before), abundance_dropped))
cat("Richness, Shannon and Desulfovibrio skip it; the per-species tests use the floored table.\n")

cov <- read_csv("data/processed/ffit_covariates.csv", show_col_types = FALSE) %>%
  distinct(subject_id, group, sex) %>%
  mutate(subject = str_replace(subject_id, "^F", "FF"))   # F012 (fructose) = FF012 (microbiome)
stopifnot(!anyDuplicated(cov$subject))

# ---- Per-sample metrics --------------------------------------------------------
samples <- meta %>%
  filter(SampleRole %in% c("participant", "donor")) %>%
  transmute(SampleID, subject = ID, role = SampleRole, week = Week,
            replicate = BiologicalReplicate) %>%
  left_join(cov %>% select(subject, arm = group, sex), by = "subject") %>%
  mutate(group = if_else(role == "donor", "Stool donor", arm))

missing_arm <- samples %>% filter(role == "participant", is.na(arm)) %>% distinct(subject)
if (nrow(missing_arm) > 0) stop("No treatment arm for: ", paste(missing_arm$subject, collapse = ", "))

ab_s     <- ab[samples$SampleID, , drop = FALSE]        # floored, renormalised
ab_raw_s <- ab_raw[samples$SampleID, , drop = FALSE]    # as MetaPhlAn reported it
samples <- samples %>%
  mutate(richness = rowSums(ab_raw_s > 0),
         shannon  = vegan::diversity(ab_raw_s, index = "shannon"),
         # Desulfovibrio is a pre-specified, low-abundance target, so it is read from the raw
         # profile: the detection floor would discard a third of the D. piger calls.
         Desulfovibrio_piger = ab_raw_s[, "Desulfovibrio_piger"],
         Desulfovibrio_fairfieldensis = ab_raw_s[, "Desulfovibrio_fairfieldensis"],
         Desulfovibrio_total = Desulfovibrio_piger + Desulfovibrio_fairfieldensis)

# ---- Average replicates ---------------------------------------------------------
# Key: one participant-week (FF012_WK0) or one donor (DS019_DON).
samples <- samples %>%
  mutate(sample_key = if_else(role == "donor", paste0(subject, "_DON"),
                              paste0(subject, "_WK", week)))

meta_avg <- samples %>%
  group_by(sample_key, subject, role, group, arm, sex, week) %>%
  summarise(n_replicates = n(),
            richness = mean(richness), shannon = mean(shannon),
            # fraction of the stools in which each Desulfovibrio was detected: shows whether a
            # baseline "present" call rests on one of three stools or on all of them
            across(all_of(desulfo_species), ~ mean(.x > 0), .names = "{.col}_frac_detected"),
            .groups = "drop") %>%
  arrange(factor(group, levels = group_levels), subject, week)

n_rep <- function(m) as.vector(table(samples$sample_key)[rownames(m)])
avg_by_key <- function(m) {
  sums <- rowsum(m, samples$sample_key)
  (sums / n_rep(sums))[meta_avg$sample_key, , drop = FALSE]
}
ab_avg     <- avg_by_key(ab_s)       # floored: the matrix the per-species tests run on
ab_raw_avg <- avg_by_key(ab_raw_s)   # unfloored: Desulfovibrio is read from this
stopifnot(all(abs(rowSums(ab_avg) - 100) < 1e-6))

# Desulfovibrio from the averaged raw profile (mean abundance over replicates; present = seen
# in at least one replicate)
meta_avg <- meta_avg %>%
  mutate(Desulfovibrio_piger = ab_raw_avg[, "Desulfovibrio_piger"],
         Desulfovibrio_fairfieldensis = ab_raw_avg[, "Desulfovibrio_fairfieldensis"],
         Desulfovibrio_total = Desulfovibrio_piger + Desulfovibrio_fairfieldensis,
         across(all_of(desulfo_vars), ~ .x > 0, .names = "{.col}_present"))

meta_avg <- meta_avg %>%
  mutate(excluded_longitudinal = sample_key %in% names(EXCLUDE_LONGITUDINAL),
         exclusion_reason = unname(EXCLUDE_LONGITUDINAL[sample_key]))
stopifnot(all(names(EXCLUDE_LONGITUDINAL) %in% meta_avg$sample_key))

# ---- Species set for the per-species tests -----------------------------------------
# Prevalence is judged on the participants' baseline samples alone: one sample per participant,
# so the seven samples of one person cannot make a species look common, and the set does not
# depend on anything that happened after the transplant. FF001's baseline is left out, as above.
bl <- meta_avg$role == "participant" & meta_avg$week == 0 & !meta_avg$excluded_longitudinal
species_filter <- tibble(
  species = colnames(ab_avg),
  prevalence_baseline = colMeans(ab_avg[bl, , drop = FALSE] > 0),
  mean_abundance_pct = colMeans(ab_avg[meta_avg$role == "participant", , drop = FALSE]),
  max_abundance_pct = apply(ab_avg[meta_avg$role == "participant", , drop = FALSE], 2, max)
) %>% mutate(keep = prevalence_baseline > PREVALENCE_MIN) %>% arrange(desc(prevalence_baseline))
write_csv(species_filter, file.path(proc_dir, "ffit_mb_species_filter.csv"))

# ---- Report ------------------------------------------------------------------------
cat("\nSamples used (FMT material excluded):", nrow(samples), "\n")
cat("Analysis units after averaging replicates:", nrow(meta_avg), "\n\n")
cat("Participants per arm:\n"); print(meta_avg %>% filter(role == "participant") %>% distinct(subject, arm) %>% count(arm))
cat("\nStool donors:", n_distinct(meta_avg$subject[meta_avg$role == "donor"]), "\n")
cat("\nParticipant-weeks per arm and week:\n")
print(meta_avg %>% filter(role == "participant") %>% count(arm, week) %>% pivot_wider(names_from = week, values_from = n))

cat("\nReplicates behind each baseline / donor value:\n")
print(meta_avg %>% filter(role == "donor" | week == 0) %>% count(group, n_replicates))

all_weeks <- 0:6
gaps <- meta_avg %>% filter(role == "participant") %>% group_by(subject) %>%
  summarise(missing_weeks = paste(setdiff(all_weeks, week), collapse = ","), .groups = "drop") %>%
  filter(missing_weeks != "")
cat("\nParticipants with missing weeks:\n"); print(gaps)

cat(sprintf("\nSpecies kept for the per-species tests: %d of %d (detected in >%.0f%% of the %d baseline samples)\n",
            sum(species_filter$keep), nrow(species_filter), 100 * PREVALENCE_MIN, sum(bl)))
cat(sprintf("They hold %.1f%% of the abundance in the participant samples.\n",
            100 * sum(ab_avg[meta_avg$role == "participant", species_filter$species[species_filter$keep]]) /
              sum(ab_avg[meta_avg$role == "participant", ])))

cat("\nFlagged out of the longitudinal analyses (kept in the tables):\n")
print(meta_avg %>% filter(excluded_longitudinal) %>% select(sample_key, arm, week, exclusion_reason))

# ---- Save ----------------------------------------------------------------------------
write_csv(meta_avg, file.path(proc_dir, "ffit_mb_meta.csv"))
saveRDS(ab_avg, file.path(proc_dir, "ffit_mb_abundance.RDS"))
write_csv(samples %>% select(SampleID, sample_key, subject, group, week, replicate, richness, shannon,
                             all_of(desulfo_vars)),
          file.path(proc_dir, "ffit_mb_replicates.csv"))
cat("\nWritten to", proc_dir, "\n")
