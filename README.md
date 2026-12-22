# FFIT

Analyses of the FFIT trial: faecal microbiota transplantation (FMT) from a healthy donor or autologous FMT, with six weeks of follow-up. Two parts:

- **Fructose kinetics:** pharmacokinetic (PK) modeling of plasma fructose from the fructose challenge tests (FCT) before and six weeks after FMT. Scripts in `scripts/fructose_modelling/`.
- **Microbiome:** shotgun metagenomics (MetaPhlAn species) of the participants at weeks 0-6 and of the stool donors. Scripts in `scripts/microbiome/`; see "Microbiome analysis" below.

## Project layout

```
data/                         git-ignored
  fructose/                   raw FCT and model metadata (untouched by any script)
  microbiome/                 MetaPhlAn tables and sample metadata (untouched by any script)
  processed/                  cleaned, tidy data (fructose 01_clean_data.R)
    microbiome/               cleaned microbiome tables (microbiome 1_datacleaning.R)
scripts/
  fructose_modelling/
    01_clean_data.R           raw -> tidy data cleaning, FFIT-specific
    02_fit_shared_kel.R       12C fitted with one kel per subject across both visits, wave structure per visit
    03_group_summary_shared_kel.R   donor vs autologous tables and plots
  microbiome/                 numbered microbiome scripts (see "Microbiome analysis")
    run_pipelines/            MetaPhlAn preprocessing and HPC launch scripts
  assets/                     code the numbered scripts load (see "Where things live")
results/                      git-ignored
  01_shared_kel/              output of fructose 02 and 03
  microbiome/                 output of the microbiome scripts
docs/
  pk-model.md                 model specification, rationale, and caveats
  methods.md                  methods text for the manuscript
```

## Fructose kinetics

The model and the engine under `scripts/assets/` come from the ERIE analysis (`~/Documents/ERIE`). FFIT uses the same challenge test and sampling schedule, so the code is a copy with FFIT's vocabulary (`group` instead of `diet`, `baseline`/`week6` instead of `baseline`/`intervention`) and no 13C6 tracer. The settings it carries were simulation-tested on ERIE and have **not** been rerun for FFIT; `docs/pk-model.md`, "Where the settings come from", says which claims rest on which evidence.

### Raw inputs

`01_clean_data.R` reads these from `data/fructose/` and writes `ffit_concentrations.csv`, `ffit_covariates.csv` and `ffit_constants.csv` to `data/processed/`:

| File | Contents |
|---|---|
| `FFIT_FCT1_fructose.xlsx` | plasma fructose (µmol/L) at the week-0 challenge, one column per subject |
| `FFIT_FCT2_fructose.xlsx` | the same at the week-6 challenge |
| `FFIT_meta_model.xlsx` | treatment arm, sex, body weight and extracellular water at each visit |

FCT1 is coded `baseline` and FCT2 `week6` everywhere downstream. The cleaning script reports the data quirks it finds. One is overridden: F007's week-0 ECW is discarded as physiologically impossible and their week-6 value is used at both visits (`ECW_DISCARD` in `01_clean_data.R`). Two are left as recorded: F001's missing week-6 ECW (filled from baseline) and three week-6 curves whose 240- and 360-min values are identical. See "Data quirks" in `docs/pk-model.md`.

### Where things live

The numbered scripts read data, run the model and write tables and plots. The model and the code it shares are in `scripts/assets/`.

| File | Contents | Loaded by |
|---|---|---|
| `pk_equations.R` | PK equations: Bateman curve, lagged second dose, delayed release | `model_12C.R`, 03 |
| `optimizer.R` | `build_objective()`, `fit_multistart()`, starting seeds, penalty settings, `r_squared()`, `aic_rss()` | `model_12C.R` |
| `curve_checks.R` | checks on the raw observations for a second wave or an onset lag | `model_12C.R` |
| `model_12C.R` | the 12C model: bounds and settings, `fit_alone()` (stage 1), `fit_shared()` (stage 2) | 02 |
| `stats.R` | linear mixed model and labels for the group summary | 03 |
| `theme_publication.R` | ggplot theme | scripts that plot |
| `tests.R` | regression tests for the files above | `pixi run test-engine` |

`pk_equations.R`, `optimizer.R`, `curve_checks.R` and `theme_publication.R` are byte-identical to ERIE's apart from one comment; `model_12C.R` differs only in its visit codes; `stats.R` and `tests.R` use `group` instead of `diet`.

### Running the pipeline

Dependencies are managed with [pixi](https://pixi.sh) (see `pixi.toml`):

```
pixi run 01-clean-data        # data/ -> data/processed/
pixi run 02-fit-shared-kel    # data/processed/ -> results/01_shared_kel/   (~3 min on 6 cores)
pixi run 03-group-summary     # results/01_shared_kel/ -> group tables and plots
pixi run pipeline             # all three in order
pixi run microbiome           # microbiome scripts 1-7 (runs 01-clean-data first)
pixi run test-engine          # regression tests for scripts/assets/
```

`01-clean-data` and `02-fit-shared-kel` list their inputs and outputs, so pixi skips them when their script, `scripts/assets/` and the files they read are unchanged and their outputs exist. Running 03 therefore reuses the existing fit and refits only after a change.

```
FFIT_N_CORES=6 pixi run 02-fit-shared-kel   # number of cores (default 1)
```

### Start here

Comments in the scripts say what the code does; the reasoning and the evidence behind it live in `docs/`.

- **What the model is and what it can/can't tell you:** `docs/pk-model.md`, starting with its "Summary". Every `ka` and `F` result assumes the same `kel` at both visits, and `F` is identified only together with `Vd` (the measured extracellular water), so report `F` conditional on that and compare it within subjects. Read "Fit quality and what to trust" and "Known limitations and open questions" before using anything in a write-up.
- **Methods text for the manuscript:** `docs/methods.md`.
- **Why the model looks the way it does:** ERIE's `docs/problems-and-fixes.md`, which records the problems found during development and the fix for each.

## Microbiome analysis

Species-level MetaPhlAn profiles from `scripts/microbiome/run_pipelines/FFIT_microbiome_datapreprocessing_21082026.R` (in `data/microbiome/`). The participants (12 per arm) gave one stool a week from week 0 to week 6, with up to three stools at week 0; the eight stool donors gave two or three. The treatment arm and sex come from `data/processed/ffit_covariates.csv` (fructose `01_clean_data.R`; F012 there is FF012 here). FMT material samples are not used yet.

| Script | What it does | Output |
|---|---|---|
| `1_datacleaning.R` | averages the week-0 stools per participant and the stools per donor; richness and Shannon are computed per stool and then averaged, abundances are averaged | `data/processed/microbiome/` |
| `2_cross_sectional.R` | richness, Shannon, Bray-Curtis beta diversity and Desulfovibrio (abundance and detection) in the donors and in each arm at baseline, week 1 and week 6 | `results/microbiome/cross_sectional/` |
| `3_lmms.R` | `y ~ arm * week + (1 \| subject)` for richness, Shannon and Desulfovibrio, and per species | `results/microbiome/lmm/` |
| `4_strainsharing.R` | StrainFlow strain sharing between participants, their FMT material and the donors, over weeks 0-6 | `results/microbiome/strainsharing/` |

`5_correlations.R` is a placeholder. Run everything with `pixi run microbiome`, or one step with `pixi run mb-3-lmms` and so on (`pixi task list`).

Things to know before using the results:

- **FF001's week-0 stool is left out of the LMMs.** It already carries their donor's strains at the level their post-FMT stools do, so it is not a pre-FMT sample (see "Strain sharing" below). It is flagged in `1_datacleaning.R` (`EXCLUDE_LONGITUDINAL`), which is the one place to change to put it back, and dropped by `3_lmms.R`. It is **kept** in `2_cross_sectional.R` and `4_strainsharing.R`, so the baseline and week-6 comparisons still include it; the same argument would apply there, which is a decision still open.
- **Missing weeks.** FF004 has no week 6, FF022 no week 5 and FF031 no weeks 1-4. Nothing is imputed: the LMMs need no complete series, so they use all 24 participants and every observed week, minus FF001's week 0.
- **Filtering happens once, in `1_datacleaning.R`.** Two separate steps:
  - a **detection floor** of 0.01% relative abundance, applied to each stool before anything is averaged, after which the sample is renormalised to 100%. It drops about 15% of all detections but only 0.15% of the abundance. **Richness, Shannon and Desulfovibrio are read from the raw profiles, without the floor.** Richness is the count of species detected, so a floor would redefine that outcome rather than clean it up; Desulfovibrio is a pre-specified target that sits near the floor, and flooring it discards a third of its detections and turns an abundance question into a question about the detection limit. The per-species tests use the floored table.
  - a **prevalence filter** choosing the species for the per-species tests in `3_lmms.R`: detected in more than 20% of the participants' baseline samples, which keeps 340 of 1442 species holding 87% of the abundance. Prevalence is judged on baseline samples alone, so the seven samples of one participant cannot make a species look common and the set does not depend on anything that happened after the transplant. FF001's baseline is left out, as above. The per-species list and its prevalence and abundance columns are in `data/processed/microbiome/ffit_mb_species_filter.csv`.
  - a single **pseudocount** for the log transform in the species screen: half the smallest non-zero value the floored table can show (0.0017%), the same for every species, so the log abundances are comparable between species instead of each being shifted by its own rarest observation. The Desulfovibrio outcomes, which bypass the floor and so have no fixed detection limit, keep a per-taxon half-minimum pseudocount.
- **Desulfovibrio is sensitive to how zeros are handled.** Flooring it at 0.01% would cut *D. piger* from 109 detections to 68 and move its arm x week p-value from 0.083 to 0.043 without any change in the data, only in the transform. That is why it is read from the raw profiles, and why neither number should be read as a robust finding.
- **Week 1 is in the cross-sectional comparisons** alongside baseline and week 6, because week 6 is late enough that a short-lived effect of the transplant could have come and gone. The plots carry a bracket only where the unadjusted p is below 0.05; every comparison is in the tests tables, with BH q-values across the 13 comparisons of each outcome.
- **Baseline detection is more sensitive.** A species counts as present at week 0 when it is found in any of up to three stools; at later weeks there is one stool. `ffit_mb_meta.csv` has the fraction of stools in which each Desulfovibrio species was found.
- **D. fairfieldensis** is found in one participant only; it is in the cross-sectional tables but not in the LMMs.

### Strain sharing

`4_strainsharing.R` reads the StrainFlow output in `data/microbiome/` (`strainsharing_merged.csv`, `thresholds_merged.csv`), produced by the run in `run_pipelines/launch_strainflow.sh`. For each pair of samples it says, per SGB, whether the two carry the same strain, or NA when the SGB cannot be compared. The sharing rate is the fraction of comparable SGBs that are shared; where a side has replicates (donor B1-B3, material UD/HM, participant week 0 B1-B3) the counts are pooled over all replicate pairs, so week 0 is not more sensitive than the single-stool weeks.

Each participant-week is compared with four reference sets: the FMT material they received, their assigned donor, their own week-0 stools (retention) and the donors they did not receive (background).

- **Who got which donor is not in the sample sheet, so the script derives it** and writes `donor_assignment.csv`. Each donor-arm material matches exactly one donor far above any other (0.68-0.98 against a runner-up below 0.11), and the participants' own post-FMT samples give the same answer. FF007 has no material sample and is assigned from their post-FMT samples alone. Autologous material matches the participant's own baseline and no donor, which is the check that the derivation is right. Seven of the eight donors were used; DS018 was not.
- **In the autologous arm the material is the participant's own stool**, so "sharing with the administered material" means retention there, not engraftment, and the two arms' numbers are not the same quantity.
- **FF001 already shares 68% of strains with their assigned donor (DS008) at week 0, before FMT**, and stays there for all six weeks, while their sharing with unrelated donors is 2%. Every other donor-arm participant is at the floor before FMT. So either FF001 already carried that donor's strains or one of their samples is not what its label says; their engraftment cannot be read as a gain. The script prints this check and writes `pre_fmt_donor_sharing_check.csv`. On this basis their week-0 sample is dropped from the LMMs (above). A scan of all sample pairs found no swap between participants: unrelated people share at most 0.20 of their strains, two samples from one person 0.61-0.91, and nothing falls in between.
