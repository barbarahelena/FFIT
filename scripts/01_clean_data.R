# =============================================================================
# 01_clean_data.R - raw FFIT data -> tidy data in data/processed/
# Barbara Verhaar
#
# Reads the two wide fructose challenge test (FCT) files and the model metadata
# and writes ffit_concentrations.csv, ffit_covariates.csv and ffit_constants.csv.
# FCT1 is the week-0 test (coded `baseline`), FCT2 the week-6 test (coded `week6`);
# FCT1/FCT2 stays the raw-file vocabulary only.
#
# Data quirks this script reports (see docs/pk-model.md, "Data quirks"):
#   - a missing ECW measurement, filled from the subject's other visit
#   - ECW values far outside the cohort's mL/kg range
#   - identical concentrations at 240 and 360 min, which look carried forward
# All are reported and kept as recorded; none is silently changed.
# =============================================================================

suppressMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readxl)
  library(tibble)
})

raw_dir <- "data"
out_dir <- "data/processed"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Fructose concentrations (12C, unlabeled; FFIT has no 13C6 tracer)
# =============================================================================

# Each file is one visit, wide: a `time` column and one column per subject.
read_fct_file <- function(path, visit_code) {
  read_xlsx(path, na = c("nan", "NaN", "NA", "")) %>%
    rename(time_min = 1) %>%
    pivot_longer(-time_min, names_to = "subject_id", values_to = "conc_umol_L") %>%
    mutate(visit = visit_code, isotope = "12C") %>%
    select(subject_id, visit, isotope, time_min, conc_umol_L)
}

concentrations <- bind_rows(
  read_fct_file(file.path(raw_dir, "FFIT_FCT1_fructose.xlsx"), "baseline"),
  read_fct_file(file.path(raw_dir, "FFIT_FCT2_fructose.xlsx"), "week6")
) %>% arrange(subject_id, visit, time_min)

# Both visits should carry the same subjects and sampling times
subj_check <- concentrations %>% distinct(subject_id, visit) %>% count(subject_id) %>% filter(n != 2)
if (nrow(subj_check) > 0) warning(nrow(subj_check), " subject(s) present at only one visit: ",
                                  paste(subj_check$subject_id, collapse = ", "))
time_check <- concentrations %>% distinct(visit, time_min) %>% count(time_min) %>% filter(n != 2)
if (nrow(time_check) > 0) warning("sampling times differ between the two visit files")

missing_conc <- concentrations %>% filter(is.na(conc_umol_L))
if (nrow(missing_conc) > 0) {
  cat("\nMissing concentrations (dropped by the fit, not imputed):\n")
  print(as.data.frame(missing_conc %>% select(subject_id, visit, time_min)))
}

# Identical values at 240 and 360 min: a flat tail over a 2-hour gap is not a
# shape fructose kinetics produce, so these look carried forward rather than
# measured. Reported, kept as recorded - the tail is what the fit reads kel from.
flat_tail <- concentrations %>%
  filter(time_min %in% c(240, 360), !is.na(conc_umol_L)) %>%
  group_by(subject_id, visit) %>%
  filter(n() == 2, n_distinct(round(conc_umol_L, 6)) == 1) %>%
  summarise(conc_umol_L = first(conc_umol_L), .groups = "drop")
if (nrow(flat_tail) > 0) {
  cat("\nIdentical concentration at 240 and 360 min (looks carried forward; kept as recorded):\n")
  print(as.data.frame(flat_tail), digits = 4)
}

write_csv(concentrations, file.path(out_dir, "ffit_concentrations.csv"))

# =============================================================================
# 2. Metadata: group, sex, weight and extracellular water (ECW) per visit
# =============================================================================

meta <- read_xlsx(file.path(raw_dir, "FFIT_meta_model.xlsx"), na = c("nan", "NaN", "NA", ""))

# The ECW columns come in as text; anything that is not a number becomes NA here
# rather than silently reaching the fit.
ecw_text <- meta %>% select(Subject_ID, ECW_wk0_L, ECW_wk6_L) %>%
  pivot_longer(-Subject_ID, names_to = "col", values_to = "text") %>%
  mutate(num = suppressWarnings(as.numeric(text))) %>%
  filter(!is.na(text), is.na(num))
if (nrow(ecw_text) > 0) {
  cat("\nNon-numeric ECW entries (treated as missing):\n"); print(as.data.frame(ecw_text))
}

# ECW measurements discarded as unreliable. Setting the value to missing here lets the
# `other_visit` rule below fill it from the subject's own other visit, and `ecw_source`
# then records that it was filled. Reasons are in docs/pk-model.md, "Data quirks".
ECW_DISCARD <- tribble(
  ~subject_id, ~visit,     ~reason,
  "F007",      "baseline", "BIA implausible: TBW 70.5 L = 72% of body weight, and ECW is inflated 1.72x against week 6 while ICW is only 1.11x"
)

long_meta <- meta %>%
  transmute(
    subject_id = Subject_ID,
    group      = Group,
    sex        = Sex,
    bw_baseline = Weight_wk0, bw_week6 = Weight_wk6,
    ecw_baseline = suppressWarnings(as.numeric(ECW_wk0_L)),
    ecw_week6    = suppressWarnings(as.numeric(ECW_wk6_L))
  ) %>%
  pivot_longer(c(bw_baseline, bw_week6, ecw_baseline, ecw_week6),
               names_to = c(".value", "visit"), names_sep = "_") %>%
  rename(bw_kg = bw, ecw_l = ecw)

# =============================================================================
# 3. Constants (dose provenance)
# =============================================================================

MW_12C <- 180.16        # g/mol, unlabeled fructose - standard value, not subject/visit-specific
DOSE_PER_KG_MG <- 1000  # 1 g/kg body weight, dissolved in water

constants <- tribble(
  ~constant,          ~value,          ~unit,
  "MW_12C",           MW_12C,          "g/mol",
  "dose_12C_per_kg",  DOSE_PER_KG_MG,  "mg/kg"
)
write_csv(constants, file.path(out_dir, "ffit_constants.csv"))

# =============================================================================
# 4. Covariates (one row per subject x visit)
# =============================================================================

covariates <- long_meta %>%
  left_join(ECW_DISCARD %>% mutate(ecw_discarded = TRUE), by = c("subject_id", "visit")) %>%
  mutate(ecw_discarded = coalesce(ecw_discarded, FALSE),
         ecw_raw_l     = ecw_l,
         ecw_l         = if_else(ecw_discarded, NA_real_, ecw_l)) %>%
  # A visit that took place (has a body weight) but has no usable ECW measurement
  # takes the subject's ECW from their other visit.
  group_by(subject_id) %>%
  mutate(
    ecw_source = case_when(!is.na(ecw_l) ~ "measured",
                           !is.na(bw_kg) & any(!is.na(ecw_l)) ~ "other_visit"),
    ecw_l      = if_else(ecw_source == "other_visit",
                         first(ecw_l[!is.na(ecw_l)], default = NA_real_),
                         ecw_l)
  ) %>%
  ungroup() %>%
  mutate(
    vd_L        = ecw_l,                      # Vd = measured ECW, see docs/pk-model.md
    ecw_ml_per_kg = 1000 * ecw_l / bw_kg,
    dose_12C_mg = DOSE_PER_KG_MG * bw_kg
  ) %>%
  arrange(subject_id, visit)

if (nrow(ECW_DISCARD) > 0) {
  cat("\nECW measurements discarded as unreliable:\n")
  print(as.data.frame(ECW_DISCARD %>% left_join(covariates %>% select(subject_id, visit, ecw_raw_l, ecw_l),
                                                by = c("subject_id", "visit"))), digits = 4, right = FALSE)
}

filled <- covariates %>% filter(ecw_source == "other_visit")
if (nrow(filled) > 0) {
  cat("\nECW taken from the subject's other visit:\n")
  print(as.data.frame(filled %>% select(subject_id, visit, ecw_l, ecw_discarded)), digits = 4)
}

# ECW far from the cohort's mL/kg range is more likely a measurement or entry
# error than real physiology. Reported, kept as recorded (as in ERIE).
med_mlkg <- median(covariates$ecw_ml_per_kg, na.rm = TRUE)
suspect <- covariates %>% filter(abs(ecw_ml_per_kg - med_mlkg) / med_mlkg > 0.40)
if (nrow(suspect) > 0) {
  cat(sprintf("\nECW more than 40%% from the cohort median of %.0f mL/kg (kept as recorded):\n", med_mlkg))
  print(as.data.frame(suspect %>% select(subject_id, visit, bw_kg, ecw_l, ecw_ml_per_kg)), digits = 4)
}

write_csv(covariates, file.path(out_dir, "ffit_covariates.csv"))

cat("\nWrote", nrow(concentrations), "concentration rows and", nrow(covariates), "covariate rows to", out_dir, "\n")
cat("Subjects:", n_distinct(covariates$subject_id),
    "| with a body weight at both visits:", covariates %>% filter(!is.na(bw_kg)) %>% count(subject_id) %>% filter(n == 2) %>% nrow(), "\n")
print(covariates %>% distinct(subject_id, group, sex) %>% count(group, sex))
