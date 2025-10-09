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
  "#55318C", 
  "#D6C682") |> 
  colorspace::desaturate(amount = 0.5)
