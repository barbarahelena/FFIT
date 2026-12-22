# =============================================================================
# 4_tcam.py - TCAM on the change from baseline in the FFIT participants
#
# Adapted from the DKFZ ALS analysis (sexdifferences_als/scripts/2_6_tcam.py). Each value is
# expressed as the log2 fold change against the participant's own week 0
# (log2((x + 0.1) / (x_week0 + 0.1)), x in %), so the factors describe how the microbiome moved
# after FMT rather than where it started. TCAM then decomposes the participants x species x
# weeks tensor; scores are one point per participant, loadings one value per species.
# Plots and PERMANOVA are in 6_tcam_plots.R.
#
# Input : data/processed/microbiome/tcam_input.csv (3_tcam_prep.R)
# Output: results/microbiome/tcam/pythonoutput/
#           df_scores.csv     participant factor scores
#           df_loadings.csv   species loadings (mode 2)
#           explained_variance.csv
# Run   : pixi run python scripts/microbiome/4_tcam.py   (from the project root)
#
# Sensitivity run, leaving participants out (here the two that dominate F1 and F2 of the main
# run, see results/microbiome/tcam/routput/factor_dominance.csv):
#   pixi run python scripts/microbiome/4_tcam.py --exclude FF025 FF012 \
#       --out results/microbiome/tcam_sensitivity/pythonoutput
# The species set stays the one chosen in 3_tcam_prep.R.
# =============================================================================

import argparse
import os
import warnings

import numpy as np
import pandas as pd

with warnings.catch_warnings():  # mprod's docstrings raise SyntaxWarnings on recent Python
    warnings.simplefilter("ignore", SyntaxWarning)
    from mprod import table2tensor
    from mprod.dimensionality_reduction import TCAM

parser = argparse.ArgumentParser(description="TCAM on the FFIT participants")
parser.add_argument("--exclude", nargs="*", default=[], help="participant IDs to leave out")
parser.add_argument("--out", default="results/microbiome/tcam/pythonoutput", help="output folder")
args = parser.parse_args()

IN_FILE = "data/processed/microbiome/tcam_input.csv"
OUT_DIR = args.out
BASELINE_WEEK = 0
PSEUDOCOUNT = 0.1  # on the % scale, as in the DKFZ analysis

os.makedirs(OUT_DIR, exist_ok=True)

# ---- Data -------------------------------------------------------------------------
df = pd.read_csv(IN_FILE)
unknown = set(args.exclude) - set(df["subject"])
assert not unknown, f"--exclude names participants not in {IN_FILE}: {sorted(unknown)}"
if args.exclude:
    print("Leaving out:", ", ".join(args.exclude))
df = df[~df["subject"].isin(args.exclude)]
df = df.sort_values(["subject", "week"]).set_index(["subject", "week"])
assert not df.isna().any().any(), "tcam_input.csv has missing values: rerun 3_tcam_prep.R"
weeks = df.index.get_level_values("week").unique()
n_per_subject = df.groupby(level="subject").size()
assert (n_per_subject == len(weeks)).all(), "every participant needs every week"
print(f"{df.shape[0]} rows: {len(n_per_subject)} participants x {len(weeks)} weeks, {df.shape[1]} species")

# log2 fold change against each participant's week 0
baseline = df.xs(BASELINE_WEEK, level="week")
lfc = np.log2((df + PSEUDOCOUNT) / (baseline.reindex(df.index.get_level_values("subject")).values + PSEUDOCOUNT))
assert np.allclose(lfc.xs(BASELINE_WEEK, level="week"), 0)

# ---- TCAM -------------------------------------------------------------------------
tensor, mode1_map, mode3_map = table2tensor(lfc)
mode1_reverse = {v: k for k, v in mode1_map.items()}
print("tensor (participants, species, weeks):", tensor.shape)

tcam = TCAM(n_components=None)  # smallest number of factors explaining > 99% of the variance
scores = tcam.fit_transform(tensor)
expvar = np.round(100 * tcam.explained_variance_ratio_, 2)
factor_names = [f"F{i}:{v}%" for i, v in enumerate(expvar, start=1)]

df_scores = pd.DataFrame(scores, columns=factor_names).rename(index=mode1_reverse)
df_scores.index.name = "subject"
df_loadings = pd.DataFrame(tcam.mode2_loadings, index=lfc.columns, columns=factor_names)
df_loadings.index.name = "species"

df_scores.to_csv(os.path.join(OUT_DIR, "df_scores.csv"))
df_loadings.to_csv(os.path.join(OUT_DIR, "df_loadings.csv"))
pd.DataFrame({"factor": [f"F{i}" for i in range(1, len(expvar) + 1)],
              "explained_variance_pct": expvar,
              "cumulative_pct": np.round(np.cumsum(expvar), 2)}).to_csv(
    os.path.join(OUT_DIR, "explained_variance.csv"), index=False)

print("Explained variance, first five factors (%):", expvar[:5])
print("Written to", OUT_DIR)
