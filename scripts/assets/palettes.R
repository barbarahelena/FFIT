# =============================================================================
# palettes.R - house colours for every figure. Source next to theme_publication.R.
#
# One rule per variable, so a colour means the same thing in every figure:
#   arm           hue        Autologous = blue, Donor FMT = vermillion (Okabe-Ito)
#   stool donors  neutral    charcoal: the reference, not a third arm
#   time          lightness  of the arm colour: baseline light, week 1 medium, week 6 full
#   strain origin purple     = came with the FMT material; greys = did not
# All sets were checked under simulated deuteranopia, protanopia and tritanopia.
# =============================================================================

ARM_COLORS  <- c(Autologous = "#0072B2", Donor = "#D55E00")
DONOR_COLOR <- "#4D4D4D"
GROUP_COLORS <- c("Stool donor" = DONOR_COLOR, ARM_COLORS)

# Tints of each arm colour, light to full (HCL lightening by 0.6, 0.3 and 0)
ARM_TINTS <- list(Autologous = c("#94C6FF", "#579BDB", "#0072B2"),
                  Donor      = c("#FFBBA9", "#FF834A", "#D55E00"))

#' Arm x visit colours, named "<arm>_<visit>". With two visits the first gets the
#' light tint and the second the full colour; with three, light, medium and full.
#' For thin lines the light tint is too faint: pass idx = c(2, 3) for medium and full.
arm_visit_colors <- function(visits, idx = if (length(visits) == 2) c(1, 3) else seq_along(visits)) {
  unlist(lapply(names(ARM_TINTS), function(a)
    setNames(ARM_TINTS[[a]][idx], paste0(a, "_", visits))))
}

# Where a participant's strain came from (strain sharing)
ORIGIN_COLORS <- c("From the material only"      = "#54278F",
                   "Both (same strain in each)"  = "#B4A7D6",
                   "Already present at baseline" = "#7F7F7F",
                   "Neither"                     = "#E3E3E3")

# Sequential scale for sharing rates (0 to 1)
SHARING_LOW  <- "#F7F7F7"
SHARING_HIGH <- "#54278F"

# Neutral pair for fit-vs-fit comparisons that have no arm or time meaning
FIT_COLORS <- c(primary = "#222222", secondary = "#999999")
