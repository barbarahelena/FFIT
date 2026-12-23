# =============================================================================
# 16S/1_datacleaning.R - FFIT duodenal 16S rRNA amplicons: analysis-ready tables
#
# Input  data/microbiome/2026_12_FFIT_1/Data/ps.2026_12_FFIT_1.global.2026-07-09.curated.RDS
#          MiCA phyloseq object after their curation (mitochondria, chloroplasts, decontam and
#          the MiCA blacklist removed, controls dropped): 46 duodenal biopsies x ASV counts
#        data/processed/ffit_covariates.csv (fructose 01_clean_data.R) for treatment arm and sex
#
# Output (data/processed/microbiome/16S/):
#   ffit_16s_meta.csv            one row per biopsy: arm, sex, week, read depth, richness, Shannon
#   ffit_16s_counts.RDS          ASV counts, bacteria only, rows matching ffit_16s_meta.csv
#   ffit_16s_genus.RDS           genus % relative abundance, floored (see below), rows matching
#   ffit_16s_genus_filter.csv    prevalence per genus and whether it enters the genus screen
#   ffit_16s_asv.RDS             the same at ASV level
#   ffit_16s_asv_filter.csv      prevalence per ASV, with its taxonomy and a plot label
#
# Design: one biopsy per participant at the gastroduodenoscopy before FMT (week 0) and one after
# (week 6). No replicates, no donor material and no week 1, so the stool analyses' donor
# reference and early weeks have no 16S counterpart.
#
# phyloseq is not needed: the object's slots are read directly (read_phyloseq below).
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
})
ps_path  <- "data/microbiome/2026_12_FFIT_1/Data/ps.2026_12_FFIT_1.global.2026-07-09.curated.RDS"
proc_dir <- "data/processed/microbiome/16S"
dir.create(proc_dir, showWarnings = FALSE, recursive = TRUE)

# Rarefaction depth for richness, Shannon and Bray-Curtis: the shallowest biopsy (2,644
# bacterial reads), so no biopsy is lost. MiCA's own report rarefies to 10,000, which on the
# bacterial reads drops six biopsies and breaks six of the 22 before/after pairs; with 12
# participants per arm that costs more than the extra depth gains. Diversity at 10,000 is also
# computed (NA below that depth) so 16S/3_lmms.R can check the result does not hinge on depth.
RAREFY_DEPTH <- NULL      # NULL = shallowest biopsy
RAREFY_DEPTH_SENS <- 10000
N_RAREFY <- 100           # diversity is averaged over this many rarefactions
# Genera kept for the per-genus tests (16S/3_lmms.R): detected in more than this fraction of the
# participants' baseline biopsies, as for the shotgun species screen.
PREVALENCE_MIN <- 0.20

# ---- Read the phyloseq object without phyloseq ------------------------------------------
# The slots are plain matrices and data frames wrapped in S4 classes. Dropping the attributes
# keeps R from trying to load phyloseq to dispatch on them.
strip <- function(x) { a <- attributes(x); attributes(x) <- NULL; list(v = x, a = a) }
read_phyloseq <- function(path) {
  ps <- readRDS(path)
  o <- strip(attr(ps, "otu_table"))
  counts <- matrix(o$v, nrow = o$a$dim[1], dimnames = o$a$dimnames)
  if (isTRUE(o$a$taxa_are_rows)) counts <- t(counts)
  s <- strip(attr(ps, "sam_data"))
  sam <- as_tibble(setNames(s$v, s$a$names)) %>% mutate(lib_id = s$a$row.names, .before = 1)
  t <- strip(attr(ps, "tax_table"))
  tax <- matrix(t$v, nrow = t$a$dim[1], dimnames = t$a$dimnames)
  list(counts = counts, sam = sam, tax = tax[colnames(counts), , drop = FALSE])
}
ps <- read_phyloseq(ps_path)
stopifnot(identical(rownames(ps$counts), ps$sam$lib_id))

# ---- Taxa: bacteria only -------------------------------------------------------------------
# 28 ASVs are Eukaryota (host or dietary 18S picked up by the primers) and a few have no
# kingdom. In biopsies the host share is high, so these would otherwise count towards richness.
is_bact <- ps$tax[, "Kingdom"] %in% "Bacteria"
cat(sprintf("ASVs: %d; non-bacterial removed: %d, holding %.2f%% of the reads\n",
            ncol(ps$counts), sum(!is_bact),
            100 * sum(ps$counts[, !is_bact]) / sum(ps$counts)))
counts <- ps$counts[, is_bact, drop = FALSE]
tax <- ps$tax[is_bact, , drop = FALSE]
counts <- counts[, colSums(counts) > 0, drop = FALSE]; tax <- tax[colnames(counts), , drop = FALSE]

# ---- Samples --------------------------------------------------------------------------------
cov <- read_csv("data/processed/ffit_covariates.csv", show_col_types = FALSE) %>%
  distinct(subject_id, group, sex)
stopifnot(!anyDuplicated(cov$subject_id))

meta <- ps$sam %>%
  transmute(lib_id, subject_id = Subject_ID, ext_id = Ext_ID,
            week = as.integer(Time_Point), timing = Primary_Test_Var) %>%
  left_join(cov %>% select(subject_id, arm = group, sex), by = "subject_id") %>%
  # FF012 is the stool ID of F012: the same subject key as the shotgun tables
  mutate(subject = str_replace(subject_id, "^F", "FF"),
         sample_key = paste0(subject, "_WK", week),
         depth = rowSums(counts))
stopifnot(all(meta$week %in% c(0, 6)),
          all((meta$week == 0) == (meta$timing == "Before FMT")),
          !anyDuplicated(meta$sample_key))
if (any(is.na(meta$arm))) stop("No treatment arm for: ", paste(meta$subject_id[is.na(meta$arm)], collapse = ", "))
rownames(counts) <- meta$sample_key

# ---- Alpha diversity, averaged over rarefactions ----------------------------------------------
rare_depth <- if (is.null(RAREFY_DEPTH)) min(meta$depth) else RAREFY_DEPTH
cat(sprintf("Read depth: %d to %d (median %d); rarefied to %d, %d times\n",
            min(meta$depth), max(meta$depth), as.integer(median(meta$depth)), rare_depth, N_RAREFY))

#' Mean richness and Shannon over n rarefactions to `depth`. Biopsies below the depth get NA.
rarefied_alpha <- function(counts, depth, n, seed) {
  ok <- rowSums(counts) >= depth
  set.seed(seed)
  runs <- replicate(n, {
    r <- vegan::rrarefy(counts[ok, , drop = FALSE], depth)
    cbind(richness = rowSums(r > 0), shannon = vegan::diversity(r, index = "shannon"))
  }, simplify = "array")
  out <- matrix(NA_real_, nrow(counts), 2, dimnames = list(rownames(counts), c("richness", "shannon")))
  out[ok, ] <- apply(runs, c(1, 2), mean)
  out
}
alpha <- rarefied_alpha(counts, rare_depth, N_RAREFY, seed = 211202)
alpha_sens <- rarefied_alpha(counts, RAREFY_DEPTH_SENS, N_RAREFY, seed = 211202)
meta <- meta %>%
  mutate(rarefy_depth = rare_depth,
         richness = alpha[, "richness"], shannon = alpha[, "shannon"],
         richness_10k = alpha_sens[, "richness"], shannon_10k = alpha_sens[, "shannon"])

# ---- Genus and ASV tables -----------------------------------------------------------------------
# Two levels for the per-taxon screen in 16S/3_lmms.R. Genus: ASVs summed by genus on the full
# counts, named "Family | Genus" where a SILVA genus name occurs in more than one family; ASVs
# without a genus are pooled as unclassified and left out of the screen, since that pool mixes
# unrelated taxa. ASV: the counts as they are, labelled with their genus and species call.
fam <- tax[, "Family"]; gen <- tax[, "Genus"]
dup <- tapply(fam, gen, function(f) n_distinct(f) > 1)
genus <- case_when(is.na(gen) ~ "unclassified",
                   gen %in% names(dup)[dup] ~ paste(fam, gen, sep = " | "),
                   TRUE ~ gen)

# Detection floor: one read in the shallowest biopsy. Depth varies forty-fold, so without a
# floor a deep biopsy detects taxa a shallow one never could, and the zeros would track depth
# rather than biology. Flooring every biopsy at the shallowest one's detection limit gives the
# table a single limit, which is what the screen's one pseudocount assumes (as in the shotgun
# data, where the floor is 0.01%). The floor applies to each level's own relative abundances.
DETECTION_FLOOR <- 100 / min(meta$depth)
bl <- meta$week == 0

#' % relative abundance with the floor applied and each biopsy renormalised, plus the
#' prevalence table that decides which taxa enter the screen
floored_table <- function(cnt, level, exclude = character()) {
  rel <- cnt / rowSums(cnt) * 100
  n_before <- sum(rel > 0)
  rel[rel < DETECTION_FLOOR] <- 0
  rel <- sweep(rel, 1, rowSums(rel), "/") * 100
  cat(sprintf("%s detection floor %.3f%% (1 read in %d): %.1f%% of detections dropped\n",
              level, DETECTION_FLOOR, min(meta$depth), 100 * (1 - sum(rel > 0) / n_before)))
  filt <- tibble(
    taxon = colnames(rel),
    prevalence_baseline = colMeans(rel[bl, , drop = FALSE] > 0),
    mean_abundance_pct = colMeans(rel),
    max_abundance_pct = apply(rel, 2, max)
  ) %>%
    mutate(keep = prevalence_baseline > PREVALENCE_MIN & !taxon %in% exclude) %>%
    arrange(desc(prevalence_baseline))
  cat(sprintf("  %d taxa; kept for the screen: %d (detected in >%.0f%% of the %d baseline biopsies), holding %.1f%% of the abundance\n",
              nrow(filt), sum(filt$keep), 100 * PREVALENCE_MIN, sum(bl),
              100 * sum(rel[, filt$taxon[filt$keep]]) / sum(rel)))
  list(rel = rel, filter = filt)
}
cat("\n")
genus_tab <- floored_table(t(rowsum(t(counts), genus)), "Genus", exclude = "unclassified")
asv_tab   <- floored_table(counts, "ASV")

# ASV labels for tables and plots: "Genus species (ASVX_12)"; species calls that list several
# candidates are cut to the genus.
sp <- tax[, "Species"]
asv_label <- paste0(ifelse(is.na(gen), paste("unclassified", coalesce(fam, "")), gen),
                    ifelse(is.na(sp) | str_detect(sp, "/"), "", paste0(" ", sp)),
                    " (", rownames(tax), ")") %>% str_squish()
asv_info <- tibble(taxon = rownames(tax), label = asv_label, genus = genus,
                   as_tibble(tax[, c("Phylum", "Class", "Order", "Family", "Genus", "Species")]))
asv_tab$filter <- asv_tab$filter %>% left_join(asv_info, by = "taxon")
genus_tab$filter <- genus_tab$filter %>% mutate(label = taxon, .after = taxon)

# ---- Report -------------------------------------------------------------------------------------
cat("\nBiopsies per arm and week:\n"); print(meta %>% count(arm, week) %>% pivot_wider(names_from = week, values_from = n))
cat("\nParticipants without a week 6 biopsy:",
    paste(setdiff(meta$subject[meta$week == 0], meta$subject[meta$week == 6]), collapse = ", "), "\n")
cat(sprintf("Biopsies below %d reads (NA in the sensitivity columns): %s\n", RAREFY_DEPTH_SENS,
            paste(meta$sample_key[meta$depth < RAREFY_DEPTH_SENS], collapse = ", ")))
cat("Desulfovibrio in the 16S data:", any(grepl("Desulfovibrio", genus)), "\n")

# ---- Save ---------------------------------------------------------------------------------------
write_csv(meta %>% select(sample_key, subject, subject_id, arm, sex, week, ext_id, lib_id, depth,
                          rarefy_depth, richness, shannon, richness_10k, shannon_10k),
          file.path(proc_dir, "ffit_16s_meta.csv"))
saveRDS(counts, file.path(proc_dir, "ffit_16s_counts.RDS"))
saveRDS(genus_tab$rel, file.path(proc_dir, "ffit_16s_genus.RDS"))
write_csv(genus_tab$filter, file.path(proc_dir, "ffit_16s_genus_filter.csv"))
saveRDS(asv_tab$rel, file.path(proc_dir, "ffit_16s_asv.RDS"))
write_csv(asv_tab$filter, file.path(proc_dir, "ffit_16s_asv_filter.csv"))
cat("\nWritten to", proc_dir, "\n")
