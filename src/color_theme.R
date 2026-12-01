# ------------------------------------------------------------------------------
# Plotting colors and theme settings
# TS O'Leary
# ------------------------------------------------------------------------------

# Colors for genotypes -- UVM colors
colors_genotypes <- c(
  "#FFD100", 
  "#154734", 
  colorspace::desaturate("#8a8c1a", amount = 0.5)
)

# Colors for maternal & zygotic stage -- Champlain college
colors_stage <- c(
  "#1f78b4", 
  "#33a02c"
)

# Colors for stabilizing -- St. Mikes colors
colors_selection <- c(
  colorspace::desaturate("#55318C", amount = 0.5),
  colorspace::desaturate("#D6C682", amount = 0.5) |> 
    colorspace::darken(amount = 0.3)
)
