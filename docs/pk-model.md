# Fructose PK model specification (FFIT)

This documents the pharmacokinetic (PK) model of plasma fructose fitted by `scripts/fructose_modelling/02_fit_shared_kel.R`, the reasoning behind it, and what its output can and cannot be used to claim. The manuscript text is in `docs/methods.md`.

The model is the one developed for the ERIE trial (`~/Documents/ERIE`, `docs/pk-model.md` and `docs/problems-and-fixes.md` there). FFIT uses the same challenge test and the same sampling schedule, so the engine in `scripts/assets/` is a copy, and the settings it carries were chosen and simulation-tested on ERIE. **The simulations have not been rerun with FFIT's own n, noise level and effect sizes.** "Where the settings come from" below says which claims rest on ERIE's evidence and which were checked here.

## Summary

**What is modelled.** For every subject x visit there is one plasma curve of unlabeled (12C) fructose after a drink of 1 g/kg body weight. It is described by one-compartment first-order oral kinetics with an absorption rate `ka`, an elimination rate `kel`, a bioavailable fraction `F` and a volume of distribution `Vd` equal to the measured extracellular water of that visit. The two visits of a subject are fitted together with one `kel` per subject and a separate `ka` and `F` per visit.

```
dose D --(ka, F)--> blood --kel--> cleared

concentration = amount in blood / Vd
```

**Formulas.** `t` is in minutes, doses in mg, `Vd` in litres and concentrations in mg/L.

```
bateman(t; D) = F * ka * D / (Vd * (ka - kel)) * (exp(-kel * t) - exp(-ka * t))      0 for t <= 0
  (when ka = kel: F * ka * D * t * exp(-ka * t) / Vd)
```

The plain model (`single_wave`) is `C(t) = bateman(t; D)`. Many curves have a post-peak dip that one absorption phase cannot produce, so `two_wave` splits the dose into an early part and a part that starts `t_lag` minutes later, with `f_delayed` the late fraction:

```
C(t) = bateman(t; (1 - f_delayed) * D) + bateman(t - t_lag; f_delayed * D)
```

Both waves share `ka`, `kel` and `F`.

**How the fit works.** `02_fit_shared_kel.R` fits the 24 subjects in two stages. Stage 1 fits each visit alone, with its own `kel`, and chooses its structure: `single_wave` always, `two_wave` when the raw data point to a second wave or `single_wave` fits less than well, and the lower AIC on that curve's residuals decides. Stage 2 fits both visits together with one `kel` per subject, keeps each visit's structure from stage 1 and re-estimates `ka`, `F`, `f_delayed` and `t_lag`. A subject has 5 parameters plus 2 for each `two_wave` visit. In the current fit 13 of the 48 curves use `single_wave` and 35 `two_wave`.

**Inputs that are not fitted.** `D` = 1000 mg x body weight in kg at that visit. `Vd` is the measured extracellular water of that visit in litres (see "Volume of distribution"). Concentrations are baseline-corrected (the fasted level is subtracted).

**Parameters.**

| Parameter | Meaning | Fitted in | Bounds | Explained in |
|---|---|---|---|---|
| `kel` | elimination rate constant (1/min) | shared fit, one per subject | [0.0099, 0.099] (t½ 7-70 min) | "Fitting bounds" |
| `ka` | absorption rate constant (1/min) | shared fit, one per visit | [1e-4, 1] | "Fitting bounds", "Why one kel per subject" |
| `F` | fraction of the dose that reaches the blood | shared fit, one per visit | [1e-4, 1] | "Fit quality and what to trust" |
| `f_delayed` | fraction of the dose in the late wave | stage 1 chooses the structure, stage 2 the value, per `two_wave` visit | [0.001, 0.999] | "The post-peak dip and the lagged-dose model" |
| `t_lag` | start of the late wave (min) | stage 1 chooses the structure, stage 2 the value, per `two_wave` visit | [30, 150] in FFIT (every curve's t=30 is above 5 mg/L) | "The post-peak dip and the lagged-dose model" |

**What to trust.** Every `ka` and `F` result is conditional on `kel` being the same at both visits: the fit attributes any change in elimination to `ka` or `F`. `F` is only interpretable within a subject because `F` and `Vd` enter the model only as `F * D / Vd`. See "Why one kel per subject" and "Fit quality and what to trust".

## Background: what's being measured

Each fructose challenge test (FCT) samples plasma at t = 0, 30, 60, 90, 120, 150, 180, 240 and 360 min after a drink of 1 g/kg body weight of unlabeled fructose. Every subject has a test at FCT1 (coded `baseline`, week 0) and FCT2 (coded `week6`, after the faecal microbiota transplantation (FMT) and the 6-week follow-up). `visit` in the cleaned data and in every downstream script is `baseline`/`week6`; `FCT1`/`FCT2` and `wk0`/`wk6` appear only as raw-file labels. The two arms are `Donor` (allogenic donor FMT) and `Autologous` (own faeces, the control arm), 12 subjects each. FFIT has no 13C6 tracer, so there is no counterpart to ERIE's `04_fit_13C6.R`.

### What the model is fit to

Before any fit:
- Concentrations are converted from µmol/L to mg/L with the molecular weight `MW_12C` in `data/processed/ffit_constants.csv`, so they match the mass unit of the dose.
- The subject's own fasted (t=0) level is subtracted from every observation of that test, since the dose is added on top of endogenous fructose.
- t=0 is excluded from fitting, because the corrected value is 0 by construction and the model predicts exactly 0 there for any parameters.
- Missing concentrations are dropped, not imputed. One is missing (F028 baseline, 150 min), so 47 curves have 8 post-dose points and one has 7.

## Data quirks

`01_clean_data.R` prints each of these. Only F007's baseline ECW is overridden; the rest are kept as recorded, so each of those is a judgement call still open.

- **F007's baseline ECW is discarded** (`ECW_DISCARD` in `01_clean_data.R`), and their week-6 value (21.9 L) is used at both visits. The full BIA record for that subject is:

  | | Week 0 | Week 6 |
  |---|---|---|
  | ECW | 37.74 L | 21.9 L |
  | ICW | 32.75 L | 29.5 L |
  | TBW | 70.49 L | 51.4 L |

  Both visits are internally consistent, but they report their percentages against different denominators, which is what makes week 6 look wrong at first glance: at week 0 ECW and ICW are given as percentages of TBW (53.5% + 46.5% = 100%), at week 6 as percentages of body weight (22.5% + 30.4% = 52.9% = TBW%). Neither is an arithmetic error.

  The decisive evidence is not the percentages but the absolute volumes. **Week 0 gives TBW = 70.49 L in a 98 kg man, 72% of body weight**, which is not attainable — normal is roughly 45-60%, and lower in obesity. Week 6 gives 51.4 L (52%), which is ordinary. The two visits also disagree unevenly: ECW is 1.72x higher at week 0 but ICW only 1.11x, so this is not a uniform calibration offset, and the compartment that is worst affected is exactly the one the model uses. Week 6's ECW/TBW ratio of 42.6% is normal; week 0's 53.5% is not.

  `Vd` enters the model only through `F`, never through `ka` or `kel`, and the data identify only `F / Vd`. Using the inflated value therefore left F007's AUC and Cmax correct but inflated their baseline `F` by the same 1.72x, which showed up as a spurious fall in `F` from baseline to week 6. Discarding it fixes `F` and changes nothing else.
- **F001 has no week-6 ECW measurement.** Their baseline value (23.97 L) is used at both visits (`ecw_source` = `other_visit`), as in ERIE. With the F007 override, two of the 48 visits carry an ECW from the subject's other visit.
- **F024, F025 and F027 have exactly identical concentrations at 240 and 360 min at week 6.** A flat tail over a two-hour gap is not a shape these kinetics produce, so these look carried forward rather than measured. The tail is what the fit reads the slow rate from, so a carried-forward point flattens it and biases that rate downward. These three curves fit well (R² 0.96-0.99), which is partly because the fit is being asked to reproduce a value that was never measured.

## Why one kel per subject

With one curve per visit, `ka` and `kel` are interchangeable. Swapping them and multiplying `F` by `ka / kel` gives exactly the same curve:

```
C(t; ka, kel, F) = C(t; kel, ka, F * ka / kel)
```

The dose passes through two first-order steps in series, and the output of two first-order delays does not depend on their order. Identical predictions give identical residuals, R² and penalties, and `F` is free, so nothing in the objective prefers one of the two solutions. A single curve identifies a fast rate `max(ka, kel)` and a slow rate `min(ka, kel)` without saying which one is absorption. When absorption is the slower step (flip-flop kinetics), the tail of the curve carries `ka`. Slow gastric emptying of a large liquid load makes this plausible for fructose.

The study hypothesis is that donor FMT changes intestinal absorption and leaves hepatic elimination unchanged. The shared fit uses this assumption: with one `kel` for both visits, an exact swap would need the same `ka` at both visits, so the change in `ka` between the visits becomes identifiable. Which of the two rates is absorption stays open: in ERIE's simulations the shared fit still put `ka` and `kel` in the wrong order in 26% to 69% of fits. The price is that any real change in `kel` is attributed to `ka` or `F`. A `ka` result from this fit has to be reported as conditional on a stable `kel`, and it cannot be used to argue that `kel` was stable.

In FFIT, the AIC comparing the shared fit (stage 2) with the stage-1 fits of the same subject (a residual variance per visit, one parameter fewer for the shared fit) has a median of -1.73. The shared `kel` has the lower AIC in 20 of 24 subjects and is worse by more than 2 in 3 (F025, F027, F029). As in ERIE, this is weak evidence for a stable `kel`: a model with one parameter fewer that absorbs a real `kel` change without a large loss of fit would give the same picture.

## The post-peak dip and the lagged-dose model

Many curves show a dip after an initial peak, then a second, often higher, rise before the final decline (F034 at both visits is the clearest). Over the 48 curves (t=0 excluded, baseline-corrected), the raw-data checks fire as follows:

| Check | Curves |
|---|---|
| `has_peak_dip_rise()` (with the tail limit) | 33/48 (69%) |
| `has_near_peak_neighbor()` | 21/48 (44%) |
| either | 42/48 (88%) |

These checks are permissive gates that decide whether `two_wave` is attempted, and the true number of curves with a second wave is unknown.

**A one-compartment curve cannot produce this shape.** A difference of two exponentials has one maximum and decreases monotonically after it, for any `ka`, `kel` and `F`. Absorption pathways that all start at t=0 and share one elimination rate converge to the same single-exponential tail, so summing them can reshape or delay a single peak and cannot create a dip followed by a second rise.

**A time-lagged second dose produces it** (`simulate_lagged_dose()` in `scripts/assets/pk_equations.R`). A fraction `f_delayed` of the dose contributes nothing until `t_lag` and then behaves like a fresh dose given at that time. The lag creates a gap between the two absorption phases, which yields a local minimum followed by a second peak. Physiologically this matches a second phase of gastric emptying: the duodenal feedback that paces emptying of a large caloric and osmotic load pauses and resumes on a timescale of tens of minutes.

`t_lag` is bounded above by 150 min. After 180 min the sampling gaps widen to 60 min (180-240) and 120 min (240-360), and a `t_lag` there would let the optimizer place a second wave where no sample can confirm or refute it.

The lower bound of `t_lag` is 5 min when the subject's own concentration at t=30 is at or below 5 mg/L and 30 min otherwise; **in FFIT every one of the 48 curves is above 5 mg/L at t=30, so the floor is 30 min throughout** and the step rule never takes its low branch. The reasoning for the step is in ERIE's `docs/pk-model.md`.

### How the dip is detected

The raw-data checks in `scripts/assets/curve_checks.R` use only a curve's observed points and involve no fitting. Fitting first and relying on AIC or R² lets a flexible model explain ordinary sampling noise around a single peak.

**`peak_dip_rise_info()`** flags a post-peak point that lies at least 15% above the straight line joining its two neighbors. A single-exponential decline is convex, so a point on it lies at or below the chord between its neighbors, and a point clearly above the chord shows non-monotonic decay even when it never exceeds an earlier point. Only points up to 180 min count, and only rises of at least 5% of the curve's peak, so noise near zero in the tail cannot qualify.

**`has_near_peak_neighbor()`** flags a curve where the point immediately before or after the peak is at least 85% of the peak's height. This catches two waves that overlap into a flat top or an irregular rise without a visible dip. t=30 is excluded as a neighbor, and a peak at t=30 is excluded outright, since closeness to the peak at the first sample reflects fast absorption. FFIT samples at the same times as ERIE, so this study-specific exclusion carries over unchanged.

### Choosing between single_wave and two_wave

The choice is made in stage 1, for each visit on its own curve, so it does not depend on the shared-`kel` assumption: a second wave cannot be selected to absorb a `kel` change between the visits. `two_wave` is attempted when the t=30 sample exists and at least one of three conditions holds: `has_peak_dip_rise()` fires, `has_near_peak_neighbor()` fires, or `single_wave` fits less than well (R² below 0.95). In the current fit `two_wave` was attempted on 44 of the 48 curves and selected on 35.

Selection is by AIC, `n ln(RSS/n) + 2k`, on the raw residuals of that curve (`k` = 3 for `single_wave`, 5 for `two_wave`). A "definite two_wave" override selects `two_wave` without the AIC comparison when the post-peak rise is 90% or more above the connecting line; **no FFIT curve reaches that threshold**, so AIC decided every case here.

**One borderline case is worth knowing about.** F016 baseline has a visible dip and rise (60/90/120 min = 71/56/78 mg/L) and the detector fires, but AIC preferred `single_wave` by 0.7 units (44.7 against 45.4) and the curve was kept single-wave with R² 0.82, the second-lowest in the cohort. F016 also has one of the five largest `ka` changes (+0.78 in log). ERIE's simulation found that a wrong structure at one visit is the main source of error in a subject's `ka` change, so F016's `ka` change should not be read individually without looking at `results/01_shared_kel/plots_individual/F016_shared_kel.pdf`.

## Volume of distribution (Vd)

`Vd` is the measured extracellular water (ECW, in litres) of each subject x visit, read from `FFIT_meta_model.xlsx`. It reaches the fits as the `vd_L` column of `ffit_covariates.csv`.

The ECF is an assumption about fructose's distribution volume. Fructose is small, freely water-soluble and unbound to protein, so it is expected to equilibrate into interstitial fluid as well as the vascular compartment. For glucose, van der Crabben et al. measured a `Vd` of 191-206 mL/kg across three tracers and showed that it equals the extracellular fluid space (ECFV, about 150-200 mL/kg). In this cohort `Vd` averages 217 mL/kg (median; range 158-275 after F007's baseline is discarded). The choice of ECF has not been checked against a fructose-specific `Vd`.

`F` enters the model only as `F * D / Vd`, so `F` scales with the assumed `Vd`, while `ka` and `kel` do not depend on it. Within-subject comparisons of `F` cancel any systematic bias in `Vd`. The measured ECW differs between the two visits of a subject by a median of 3.1%, so a paired `F` comparison also carries the visit-to-visit variation of the ECW measurement. Body weight is near-identical at the two visits (median change 0 kg), so the dose is effectively the same at both visits for most subjects.

## Fitting bounds (why these numbers)

| Parameter | Bounds | Rationale |
|---|---|---|
| `kel` | [ln 2 / 70, ln 2 / 7] = [0.0099, 0.099] /min (t½ 7-70 min) | Smith et al. 1953 report a fructose half-life of about 20-25 min in normal subjects, longer in hepatic disease. The range is centered on that value on a log scale (geometric midpoint 22 min). |
| `ka` | [1e-4, 1] /min | Wide, because absorption-rate differences between visits are the research question. |
| `F` | [1e-4, 1] | A fraction of a dose. |

Two soft penalties are added to the objective. The first pulls the predicted Tmax above 10 min (weight 50), which rules out a degenerate solution that absorbs and clears almost instantly and produces a sharp spike between the fasting sample and the first sample at 30 min. At a `two_wave` visit it also applies to each wave's own peak. The second pulls the predicted Cmax to within ±10% of the observed maximum (weight 20), which discourages systematic over- or undershoot of the peak and leaves the rest of the curve free. Both are evaluated on a fine time grid, because degenerate solutions look fine at the sparse observed points, and both are smooth (zero within the limit, squared beyond it), because L-BFGS-B relies on finite-difference gradients.

## Fitting procedure

PK objective surfaces have several local minima, so every fit uses multi-start bounded optimization (`fit_multistart()` in `scripts/assets/optimizer.R`, `optim` with L-BFGS-B) and keeps the best solution.

**Objective.** Per curve, the residual sum of squares divided by the curve's total sum of squares (roughly 1 - R²), plus the two penalties. The shared fit sums this over the two visits of a subject. Residuals are unweighted: a proportional weighting `1 / pred²` is available in `build_objective()` and is switched off, because it discounts the peak region where early features of the curve live.

**Starting points.** Every fit starts from four fixed rate seeds and nine `ka` = `kel` diagonal seeds (`v` from 0.008 to 0.07), each paired with one wave seed for every `two_wave` visit, plus 30 random seeds (log-uniform for the rates). The wave seeds include `f_delayed` near 0 (which recovers a plain Bateman fit), dip-like seeds, and `t_lag` at the dip's trigger time and 20 and 40 min before it. The diagonal seeds matter because the objective near `ka` = `kel` is narrow and generic seeds rarely land there. In stage 1, `two_wave` also starts from the `single_wave` fit combined with every wave seed. Stage 2 also starts from the stage-1 estimates. `maxit` is 80.

**Retry.** A fit with `kel` within 1e-4 of a bound, a visit with R² below 0.70 or no convergence may sit in a worse local optimum. It is searched again from its estimate, a grid over `kel`'s range when `kel` is at a bound and 80 random seeds, with `maxit` 100, and replaced only by a fit with a lower objective. In the current fit 3 stage-1 fits were retried (all 3 improved) and 4 stage-2 fits (2 improved).

**Parameter scaling.** `fit_multistart()` sets L-BFGS-B's `parscale` per start from that start's own magnitude (floored at 1% of the bound range). Bounds such as [1e-4, 1] for `ka` are wide relative to typical fitted values, and a scale set from the bound width leaves the search stuck near its start.

**Reproducibility.** Subjects run in parallel with `parallel::mclapply()`. Each fit seeds its random starts from the subject ID, the visit and the structure (`string_seed()`), so results do not depend on the number of cores or the row order.

## Fit quality and what to trust

In the current fit (`results/01_shared_kel/shared_kel_fits.csv`, 24 subjects, 48 curves) the median R² is 0.974 (10th percentile 0.901, minimum 0.809). No curve is below 0.70 and 4 are below 0.90. No subject has `kel` at either bound, so all 24 subjects pass the inclusion rule of the group summary (R² ≥ 0.70 and `kel` away from both bounds) at both visits. The median residual SD is 4.9 mg/L.

The shared `kel` has a median of 0.0214 /min (t½ 32 min, interquartile range 0.019-0.030), comfortably inside its bounds. In 24 of the 48 curves the fitted `ka` is below `kel`. The median `F` is 0.060 (range 0.023-0.214); see "How F compares with ERIE" below. Among `two_wave` curves, `t_lag` has a median of 73 min (range 42-147) and `f_delayed` a median of 0.35.

**Interpretable within a subject:**
- The change in `ka` between visits, conditional on a stable `kel`.
- The change in `F` between visits: a systematic `Vd` bias applies equally to both visits and cancels. This holds for F007 too now that both visits use the same ECW, but it makes their `F` change rest on one measurement.
- Curve metrics derived from the fitted curve (Cmax, Tmax, AUC), which do not depend on how the rates are labeled.

**Interpretable only with caveats:**
- `ka` and `kel` as absolute values. Without the shared-`kel` assumption the curve identifies only the fast and the slow rate (see "Why one kel per subject").
- `F` on its own. The data identify only `F / Vd`, so a small `F` with a small `Vd` cannot be told from a large `F` with a large `Vd`. An IV tracer dose or a measured fructose `Vd` would resolve it, and this protocol has neither. Report `F` conditional on `Vd` = measured ECW.
- Extrapolated quantities, such as AUC beyond 360 min, which are projections beyond the last observation.

### How F compares with ERIE

FFIT's median `F` is 0.060 against ERIE's 0.067, which looks like less fructose reaching the circulation. It is not: the difference is not significant (Wilcoxon p = 0.34 across the 48 and 66 curves) and it is arithmetic rather than physiological.

`F` is never identified on its own. The data fix `F / Vd`, and the exposure they actually measure is `AUC = F * D / (Vd * kel)`. With `D / Vd` and the AUC held fixed, `F` is proportional to `kel`. The two trials line up on exactly that:

| | ERIE | FFIT | ratio |
|---|---|---|---|
| median body weight (kg) | 87 | 105 | 1.21 |
| median `Vd` (L) | 20.0 | 23.2 | 1.16 |
| median ECW (mL/kg) | 225 | 217 | 0.96 |
| median `D / Vd` (mg/L) | 4454 | 4598 | 1.03 |
| median observed Cmax (mg/L) | 86.7 | 89.6 | 1.03 |
| median `kel` (1/min) | 0.0247 | 0.0214 | 0.87 |
| median `F` | 0.067 | 0.060 | 0.90 |
| median `F / kel` | 2.72 | 2.83 | 1.03 |

`F / kel` is identical between the trials, so the whole 10% gap in `F` is the 13% gap in `kel`. Within each trial, log `F` and log `kel` correlate at r = 0.88 (ERIE) and r = 0.67 (FFIT) for the same reason. Note also that `D / Vd` barely differs even though FFIT participants are 21% heavier: a 1 g/kg dose and a `Vd` that scales with weight cancel almost exactly.

Reading the lower `F` as reduced absorption would in fact be backwards. Systemic exposure is **higher** in FFIT: median AUC 12625 against 11324 mg·min/L (p = 0.008), because the lower `kel` more than offsets the lower `F`.

An `F` near 0.06 in both trials means roughly 6% of an oral fructose dose appears in the central compartment as fructose, which is what near-complete first-pass hepatic extraction of fructose predicts. Both trials agree on that, and in both it is conditional on `Vd` = measured ECW. The comparison is between two separate cohorts and is observational.

### Known limitations and open questions

- **Three shared fits stop at `maxit` after the retry**: F007, F018 and F027 (`converged` = FALSE); their retry found no better optimum.
- **The simulations were not rerun for FFIT.** The structure rule, the bounds and the shared-`kel` design were validated by simulation on ERIE's design (33 subjects, the same sampling times, noise 4.3 mg/L). FFIT has the same sampling design and a similar noise level (4.9 mg/L) but 24 subjects, so power is lower than the numbers quoted from ERIE and the error rates per curve should carry over roughly. If a `ka` result becomes a headline claim, rerun ERIE's `scripts/simulations/` with FFIT's n, arms and noise.
- **About one curve in six may have the wrong structure** (ERIE's simulation figure). A large `ka` change in a single subject is more likely when the structure of one visit is wrong; F016 is the known borderline case here.
- **A wave's peak can land late.** Nothing limits the peak time of a wave beyond `t_lag`'s 150 min cap, so a slow `ka` can place a peak well after `t_lag`. One FFIT `t_lag` is at 147 min, close to the cap; its wave peaks inside the 180-240 min gap, where no sample constrains it.

## Output files

Generated by `02_fit_shared_kel.R` into `results/01_shared_kel/` (git-ignored):

- `visit_fits.csv`: stage 1, one row per subject x visit: the selected structure, `ka`, `kel`, `F`, `f_delayed`, `t_lag`, R², `kel_at_bound`, `converged`, `retried`, `retry_improved`, whether `two_wave` was tried and the definite override fired, the AIC of both structures, RSS, number of points, `group` and `structure_rule`.
- `shared_kel_fits.csv`: stage 2, one row per subject: the structure of each visit (`model_b`, `model_i`), `kel_shared`, `ka_b`, `ka_i`, `F_b`, `F_i`, the wave parameters of each `two_wave` visit, the R² of each visit (`r2_b`, `r2_i`), `kel_at_bound`, `converged`, `retried`, `retry_improved`, the stage-1 estimates (`ka_b_indep`, `kel_b_indep`, ...), the RSS and number of points per visit, `delta_aic` (shared minus stage 1; negative favors the shared `kel`), `ka_change_log`, `group` and `structure_rule`. Suffix `_b` is baseline and `_i` is week 6.
- `plots_individual/`: one figure per subject with both visits, the shared fit and the stage-1 fit of each visit, and the stage-1 AIC of both structures.
- `shared_kel_wilcoxon.csv`: paired Wilcoxon on the log ratio of week 6 to baseline, per arm, for `ka` from the shared fit and `ka` and `kel` from the stage-1 fits.

`03_group_summary_shared_kel.R` reads these and writes the arm tables and plots to `results/01_shared_kel/group_summary/`. It leaves `kel` out of every table, test and boxplot, because it is assumed equal at both visits. The outcomes are `ka` and `F` per visit, and Cmax, Tmax and AUC derived from each subject's fitted curve. Within-arm changes are tested with a paired Wilcoxon signed-rank test on the log ratio (Tmax untransformed) and with a random-intercept linear mixed model whose `group x visit` interaction tests whether the change differs between arms. The share of curves needing `two_wave` is compared between arms with Fisher's exact test.

## Where the settings come from

| Setting | Chosen on | Checked on FFIT |
|---|---|---|
| One-compartment Bateman model, `two_wave` extension | ERIE (a one-compartment curve cannot produce the observed dip) | Yes: the same dip shape is present in 69% of FFIT curves |
| `kel` bounds (t½ 7-70 min) | Literature (Smith 1953), not trial-specific | Yes: no FFIT subject's `kel` lands at either bound |
| Structure rule `tail_limit`, its thresholds and the definite override | ERIE simulations (`scripts/simulations/04_structure_selection.R` there) | Partly: the rule runs and no curve triggers the override; its error rate on FFIT data is unknown |
| Shared `kel` per subject | ERIE simulations and the trial hypothesis | Partly: `delta_aic` favors it in 20 of 24 subjects, which is weak evidence (see "Why one kel per subject") |
| Penalty weights, seeds, retry rule, `maxit` | ERIE | Yes, indirectly: all 48 curves converge to R² ≥ 0.81 with `kel` inside its bounds |
| `t_lag` bounds [5 or 30, 150] | ERIE's sampling schedule, identical here | Yes: every FFIT curve takes the 30-min floor |
| Statistical tests (Wilcoxon, LMM, Fisher) | ERIE | Yes: `pixi run test-engine` checks the LMM recovers a known effect |

## References

- Smith LH Jr, Ettinger RH, Seligson D, Lightcap PL. *A comparison of the metabolism of fructose and glucose in hepatic disease and diabetes mellitus.* J Clin Invest. 1953;32(4):273-282. doi:10.1172/JCI102736
- van der Crabben SN, et al. *Relationship between glucose volume of distribution and the extracellular space: a multiple tracer study.* Metabolism. 2011.
