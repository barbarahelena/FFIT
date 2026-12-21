# FFIT microbiome data preparation
# Input: combined_table.txt
#
# Outputs:
# Abundance table: FFIT_sg_abundance.RDS and .csv
# taxonomy table: FFIT_sg_taxtable.RDS and .csv
# matched metadata: FFIT_sg_metadata.RDS and .csv
#
# Amir H. Alizadeh Bahmani
# 21082026

rm(list = ls())

library(dplyr)
library(stringr)
library(tidyr)

setwd("/Users/amir/Nextcloud/ERIE_FFIT/FFIT")

# =============================================================================
# 1. Read MetaPhlAn table
# =============================================================================
df <- read.table(
  "/Users/amir/Nextcloud/ERIE_FFIT/FFIT/metaphlan/combined_table.txt",
  header = TRUE,
  sep = "\t",
  skip = 1,
  check.names = FALSE
)

dim(df)
colnames(df)
head(df$clade_name)

# Keep only species level
df_species <- df %>%
  filter(
    str_detect(clade_name, "s__") &
      !str_detect(clade_name, "t__")
  )

head(df_species$clade_name)

# =============================================================================
# 2. Taxonomy table
# =============================================================================
clade <- df_species$clade_name

cladesplit <- str_split(
  clade,
  "\\|",
  n = 8,
  simplify = TRUE
)

cladesplit <- as.data.frame(cladesplit[, -8])

colnames(cladesplit) <- c(
  "Kingdom",
  "Phylum",
  "Class",
  "Order",
  "Family",
  "Genus",
  "Species"
)

cladesplit <- cladesplit %>%
  mutate(
    across(
      everything(),
      ~ str_remove_all(.x, "[a-z]__")
    )
  )

cladesplit$rowname <- clade

colnames(cladesplit)
head(cladesplit)

saveRDS(
  cladesplit,
  "/Users/amir/Nextcloud/ERIE_FFIT/FFIT/Downstream_data/FFIT_sg_taxtable.RDS"
)

write.csv(
  cladesplit,
  "/Users/amir/Nextcloud/ERIE_FFIT/FFIT/Downstream_data/FFIT_sg_taxtable.csv",
  row.names = TRUE
)

# =============================================================================
# 3. Species abundance table / OTU table
# =============================================================================
rownames(df_species) <- cladesplit$Species[
  match(
    cladesplit$rowname,
    df_species$clade_name
  )
]

df_species$clade_name <- NULL

df_species <- t(
  as.matrix(df_species)
)

# Check range of individual species abundances
range(
  as.numeric(df_species),
  na.rm = TRUE
)

# Check total species abundance per sample
summary(
  rowSums(df_species)
)

# See all sample totals
rowSums(df_species)

# Normalize species-level abundances so each sample sums to 1
df_species_rel <- sweep(
  df_species,
  1,
  rowSums(df_species),
  FUN = "/"
)

# Check
summary(rowSums(df_species_rel))
range(df_species_rel)

saveRDS(
  df_species_rel,
  "/Users/amir/Nextcloud/ERIE_FFIT/FFIT/Downstream_data/FFIT_sg_abundance.RDS"
)

write.csv(
  df_species_rel,
  "/Users/amir/Nextcloud/ERIE_FFIT/FFIT/Downstream_data/FFIT_sg_abundance.csv",
  row.names = TRUE
)

# =============================================================================
# 4. Metadata
# =============================================================================
# FFIT has several sample categories:
# Participant longitudinal samples:
#
#   FFIT_FF012_WK0_B1
#   FFIT_FF012_WK0_B2
#   FFIT_FF012_WK0_B3
#   FFIT_FF012_WK2_NB
#
# FMT material:
#   FFIT_FM012_FMT_UD
#   FFIT_FM012_FMT_HM
#
# Donor samples:
#   FFIT_DS019_DON_B1
#   FFIT_DS019_DON_B2
#   FFIT_DS019_DON_B3
#
# Definitions: (second part of the sample ID)
# FF = FFIT participant
# FM = FMT material
# DS = donor
#
# WK = study week (third part of the sample ID)
#
# Biological replicates or FMT type: (forth part of the sample id)
# B1-B3 = biological stool replicate
# NB = no biological replicate
# UD = undiluted FMT material
# HM = homogenized FMT material
# =============================================================================
FFIT_metadata <- data.frame(
  SampleID = rownames(df_species_rel)
)

# First split the standardized four-part sample ID.
#
# Examples:
#
# FFIT_FF012_WK0_B1
# FFIT_FM012_FMT_UD
# FFIT_DS019_DON_B1

FFIT_metadata <- FFIT_metadata %>%
  separate(
    SampleID,
    into = c(
      "Study",
      "ID",
      "Timepoint_raw",
      "SampleType_raw"
    ),
    sep = "_",
    remove = FALSE
  )

rownames(FFIT_metadata) <- FFIT_metadata$SampleID

# =============================================================================
# 4.1 Classify sample role
# =============================================================================
# FF... = participant sample
# FM... = FMT material
# DS... = donor sample

FFIT_metadata <- FFIT_metadata %>%
  mutate(
    SampleRole = case_when(
      str_detect(ID, "^FF") ~ "participant",
      str_detect(ID, "^FM") ~ "FMT",
      str_detect(ID, "^DS") ~ "donor",
      TRUE ~ NA_character_
    )
  )


table(
  FFIT_metadata$SampleRole,
  useNA = "ifany"
)

# =============================================================================
# 4.2 Participant time point
# =============================================================================
# Timepoint is meaningful for longitudinal participant samples.
# WK0, WK1, WK2, ...
#
# Donor and FMT samples are not longitudinal participant time points,
# therefore Timepoint is NA for those samples.

FFIT_metadata <- FFIT_metadata %>%
  mutate(
    Timepoint = case_when(
      SampleRole == "participant" &
        str_detect(Timepoint_raw, "^WK[0-9]+$") ~ Timepoint_raw,
      
      TRUE ~ NA_character_
    )
  )


table(
  FFIT_metadata$Timepoint,
  useNA = "ifany"
)

# =============================================================================
# 4.3 Biological replicate
# =============================================================================
# B1-B3 represent biological stool replicates.
#
# NB = no biological replicate.
#
# Biological replicate information occurs for:
#   - participant baseline samples
#   - donor samples

FFIT_metadata <- FFIT_metadata %>%
  mutate(
    BiologicalReplicate = case_when(
      str_detect(SampleType_raw, "^B[0-9]+$") ~ SampleType_raw,
      SampleType_raw == "NB" ~ "NB",
      TRUE ~ NA_character_
    )
  )


table(
  FFIT_metadata$BiologicalReplicate,
  useNA = "ifany"
)

# =============================================================================
# 4.4 FMT preparation type
# =============================================================================
# UD = undiluted FMT material
# HM = homogenized FMT material

FFIT_metadata <- FFIT_metadata %>%
  mutate(
    FMT_type = case_when(
      SampleRole == "FMT" &
        SampleType_raw == "UD" ~ "UD",
      
      SampleRole == "FMT" &
        SampleType_raw == "HM" ~ "HM",
      
      TRUE ~ NA_character_
    )
  )


table(
  FFIT_metadata$FMT_type,
  useNA = "ifany"
)

# =============================================================================
# 4.5 Numerical week
# =============================================================================
# Keep the original WK variable but also create a "numerical" week variable
# for later longitudinal analyses.

FFIT_metadata <- FFIT_metadata %>%
  mutate(
    Week = case_when(
      !is.na(Timepoint) ~
        as.numeric(
          str_remove(
            Timepoint,
            "^WK"
          )
        ),
      
      TRUE ~ NA_real_
    )
  )

table(
  FFIT_metadata$Week,
  useNA = "ifany"
)

# =============================================================================
# 4.6 Check the FFIT sample structure
# =============================================================================
head(
  FFIT_metadata
)

table(
  FFIT_metadata$SampleRole,
  FFIT_metadata$Timepoint,
  useNA = "ifany"
)

table(
  FFIT_metadata$SampleRole,
  FFIT_metadata$BiologicalReplicate,
  useNA = "ifany"
)

table(
  FFIT_metadata$SampleRole,
  FFIT_metadata$FMT_type,
  useNA = "ifany"
)

# =============================================================================
# 4.7 Check expected ID patterns
# =============================================================================
# All samples should belong to FFIT
table(
  FFIT_metadata$Study,
  useNA = "ifany"
)

# Check whether anything could not be classified
FFIT_metadata %>%
  filter(
    is.na(SampleRole)
  )

# Check participant samples without a time point
FFIT_metadata %>%
  filter(
    SampleRole == "participant",
    is.na(Timepoint)
  )

# Check FMT samples without FMT type
FFIT_metadata %>%
  filter(
    SampleRole == "FMT",
    is.na(FMT_type)
  )

# Check donor samples without a biological replicate
FFIT_metadata %>%
  filter(
    SampleRole == "donor",
    is.na(BiologicalReplicate)
  )

# =============================================================================
# 4.8 Save metadata
# =============================================================================
saveRDS(
  FFIT_metadata,
  "/Users/amir/Nextcloud/ERIE_FFIT/FFIT/Downstream_data/FFIT_sg_metadata.RDS"
)

write.csv(
  FFIT_metadata,
  "/Users/amir/Nextcloud/ERIE_FFIT/FFIT/Downstream_data/FFIT_sg_metadata.csv",
  row.names = TRUE
)

# =============================================================================
# 5. Final checks
# =============================================================================
dim(df_species_rel)
dim(cladesplit)
dim(FFIT_metadata)

identical(
  rownames(df_species_rel),
  rownames(FFIT_metadata)
)

identical(
  colnames(df_species_rel),
  cladesplit$Species
)

summary(
  rowSums(df_species_rel)
)

# =============================================================================
# Final QC
# =============================================================================
cat(
  "Samples:",
  nrow(df_species_rel),
  "\n"
)

cat(
  "Species:",
  ncol(df_species_rel),
  "\n"
)

cat(
  "Missing values:",
  sum(is.na(df_species_rel)),
  "\n"
)

summary(
  rowSums(df_species_rel)
)

cat(
  "\nSample roles:\n"
)

print(
  table(
    FFIT_metadata$SampleRole,
    useNA = "ifany"
  )
)

cat(
  "\nParticipant time points:\n"
)

print(
  table(
    FFIT_metadata$Timepoint[
      FFIT_metadata$SampleRole == "participant"
    ],
    useNA = "ifany"
  )
)

cat(
  "\nBiological replicates:\n"
)
print(
  table(
    FFIT_metadata$BiologicalReplicate,
    useNA = "ifany"
  )
)

cat(
  "\nFMT types:\n"
)

print(
  table(
    FFIT_metadata$FMT_type,
    useNA = "ifany"
  )
)

stopifnot(
  identical(
    rownames(df_species_rel),
    rownames(FFIT_metadata)
  )
)

stopifnot(
  identical(
    colnames(df_species_rel),
    cladesplit$Species
  )
)

stopifnot(
  nrow(df_species_rel) == 270
)

stopifnot(
  all(
    FFIT_metadata$Study == "FFIT"
  )
)

stopifnot(
  !anyDuplicated(
    FFIT_metadata$SampleID
  )
)

cat(
  "All checks passed.\n"
)

