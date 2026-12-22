# =============================================================================
# 3_tcam_prep.R - participant x week x species table for TCAM (4_tcam.py)
#
# TCAM needs a complete tensor: every participant at every week (0-6). Rules for gaps:
#   - one missing week between two observed weeks: mean of the neighbouring weeks
#     (as impute_missing() in the DKFZ ALS analysis)
#   - a missing last week (no week 6) or two or more consecutive missing weeks: the participant
#     is left out of TCAM. The LMMs in 7_lmms.R keep everyone.
# With the current data: FF022 week 5 is imputed; FF004 (no week 6) and FF031 (weeks 1-4
# missing) are left out.
#
# Species filter: >= prev_threshold % in >= prev_fraction of the participant samples
# (settings below), computed on the observed samples before imputation.
# Values stay as % relative abundance; 4_tcam.py takes the log2 fold change against week 0.
#
# Input : data/processed/microbiome/ (1_datacleaning.R)
# Output: data/processed/microbiome/tcam_input.csv, tcam_subjects.csv
# =============================================================================

suppressPackageStartupMessages(library(tidyverse))
proc_dir <- "data/processed/microbiome"
desulfo_species <- c("Desulfovibrio_piger", "Desulfovibrio_fairfieldensis")
# Prevalence filter (as in the DKFZ ALS analysis, and the same as in 7_lmms.R): keep a species
# that reaches 0.05% relative abundance in at least 10% of the participant samples
prev_threshold <- 0.05
prev_fraction  <- 0.10

meta <- read_csv("data/processed/microbiome/ffit_mb_meta.csv", show_col_types = FALSE)
abund <- readRDS("data/processed/microbiome/ffit_mb_abundance.RDS")   # %, rows match meta
stopifnot(identical(rownames(abund), meta$sample_key))
WEEKS <- 0:6

part <- meta %>% filter(role == "participant", !excluded_longitudinal)
dropped <- meta %>% filter(role == "participant", excluded_longitudinal)
if (nrow(dropped) > 0) cat("Left out (flagged in 1_datacleaning.R):",
                           paste(dropped$sample_key, collapse = ", "), "\n")
ab   <- abund[part$sample_key, , drop = FALSE]

# ---- Species filter ---------------------------------------------------------------
keep <- colSums(ab >= prev_threshold) >= prev_fraction * nrow(ab)
ab <- ab[, keep, drop = FALSE]
cat(sprintf("Species kept: %d of %d (>= %.2f%% in >= %.0f%% of %d participant samples)\n",
            sum(keep), length(keep), prev_threshold, 100 * prev_fraction, nrow(ab)))
for (s in desulfo_species) cat(sprintf("  %s kept: %s\n", s, s %in% colnames(ab)))

long <- bind_cols(part %>% select(subject, week), as_tibble(ab))

# ---- Gaps --------------------------------------------------------------------------
gap_rule <- part %>% group_by(subject) %>%
  summarise(missing = list(setdiff(WEEKS, week)), .groups = "drop") %>%
  mutate(n_missing = lengths(missing),
         action = map_chr(missing, function(m) {
           if (length(m) == 0) return("complete")
           # TCAM expresses every week as a fold change against week 0, so a participant
           # without week 0 has no reference and cannot be included at all.
           if (min(WEEKS) %in% m) return("excluded: no week 0, the TCAM reference")
           if (max(WEEKS) %in% m) return("excluded: no week 6")
           if (any(diff(sort(m)) == 1)) return("excluded: consecutive weeks missing")
           "imputed: mean of neighbouring weeks"
         }),
         missing = map_chr(missing, ~ paste(.x, collapse = ",")))
cat("\nGap handling:\n"); print(gap_rule %>% filter(action != "complete"))

included <- gap_rule$subject[!str_starts(gap_rule$action, "excluded")]
long <- long %>% filter(subject %in% included) %>%
  complete(subject, week = WEEKS) %>% arrange(subject, week)

sp <- colnames(ab)
long <- long %>% group_by(subject) %>%
  mutate(imputed = if_any(all_of(sp), is.na),
         across(all_of(sp), ~ if_else(is.na(.x), (lag(.x) + lead(.x)) / 2, .x))) %>%
  ungroup()
stopifnot(!anyNA(long[sp]))

subjects <- part %>% distinct(subject, arm, sex) %>% filter(subject %in% included)
cat("\nParticipants in TCAM per arm:\n"); print(count(subjects, arm))

write_csv(long %>% select(subject, week, all_of(sp)), file.path(proc_dir, "tcam_input.csv"))
write_csv(subjects %>% left_join(gap_rule %>% select(subject, missing, action), by = "subject"),
          file.path(proc_dir, "tcam_subjects.csv"))
write_csv(gap_rule, file.path(proc_dir, "tcam_gap_handling.csv"))
cat("\nWritten tcam_input.csv (", nrow(long), "rows x", length(sp), "species ) to", proc_dir, "\n")
