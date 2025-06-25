# ------------------------------------------------------------------------------
# Functions for v-test
# TS O'Leary
# ------------------------------------------------------------------------------

# Function: v_test -------------------------------------------------------------
# Description: Fraser’s variance test for selection
# Inputs: 
#   parent1, parent2, F2: numeric vectors of the expression values
#   n_perm: number of permutations -- defaults to 10000
#   heritability: broad-sense heritability of trait -- defaults to 1
#   cross_design_const: a constant to account for crossing design 
#      named c in Fraser 2020 -- defaults to 0.5 for diploid F2 cross
# Outputs: v, p-value, v_perms: see below
#   v: v = (σ²_par − (σ²_p1/4n_p1) - (σ²_p2/4n_p2)) / (σ²_F2 * H² * c)
#   p_value_dir: directional selection p-value
#   p_value_stab: stabilizing selection p-value
#   v_perms: vector of permutated v’s -- length = n_perm

v_test <- function(parent1, 
                   parent2, 
                   F2, 
                   n_perm = 10000,
                   estimate_heritability = FALSE,
                   cross_design_const = 0.5) {
  
  ### Numerator calculations ----
  
  # Number of replicates in parental lines
  n1 <- length(parent1); n2 <- length(parent2)
  
  # Means of parental lines
  m1 <- mean(parent1); m2 <- mean(parent2)
  
  # Between‐strain variance (two means): (m1−m2)^2 / 4
  var_par <- (m1 - m2)^2 / 4
  
  # Small‐sample bias correction
  bias_correction <- var(parent1) / (4 * n1) + var(parent2) / (4 * n2)
  
  # Corrected parental variance -- floored at zero
  numerator <- max(var_par - bias_correction, 0)
  
  ### Denominator calculations ----
  # Variance of F2 segregants
  var_F2 <- var(F2)
  
  # Heritability estimate
  if (estimate_heritability) {
    heritability <- max(
      (var_F2 - mean(var(parent1), var(parent2))) / var_F2,
      0)
  } else {
   heritability <- 1 
  }
  
  # Denominator
  denominator<- var_F2 * heritability * cross_design_const
  
  ### V-test statistic observed ----
  v <- numerator / denominator
  
  # Create empty vectors for v-test permutation calculations
  v_perms  <- numeric(n_perm)
  
  # Permutation loop
  for(i in seq_len(n_perm)) {
    
    # Sample p1 and p2 from F2
    p1_perm <- sample(F2, size = n1, replace = TRUE)
    p2_perm <- sample(F2, size = n2, replace = TRUE)
    
    # Recompute stats on permuted labels
    m1_perm <- mean(p1_perm); m2_perm <- mean(p2_perm)
    var_par_perm <- (m1_perm - m2_perm)^2 / 4
    bias_correction_perm <- var(p1_perm) / (4 * n1) + var(p2_perm) / (4 * n2)
    numerator_perm <- max(var_par_perm - bias_correction_perm, 0)
    v_perm <- numerator_perm / denominator
    v_perms[i] <- v_perm
  }
  
  ### p-value calculation ----
  # Count fraction of permutated vs with greater deviation than observed
  p_value_dir <- mean(v_perms >= v)
  p_value_stab <- mean(v_perms <= v)
  
  # Return a list of the output values
  list(v = v,
       heritability = heritability,
       p_value_dir = p_value_dir,
       p_value_stab = p_value_stab,
       v_perms = v_perms)
  
} ### End of function -----


# Function: v_test_nonparametric -----------------------------------------------
# Description: Fraser’s variance test for selection -- nonparametric test
#    adapted from Kern et al. 2021
# Inputs: 
#   parent1, parent2, F2: numeric vectors of the expression values
#   n_perm: number of permutations -- defaults to 10000
#   heritability: broad-sense heritability of trait -- defaults to 1
#   cross_design_const: a constant to account for crossing design 
#      named c in Fraser 2020 -- defaults to 0.5 for diploid F2 cross
# Outputs: v, p-value, v_perms: see below
#   v: v = (σ²_par − (σ²_p1/4n_p1) - (σ²_p2/4n_p2)) / (σ²_F2 * H² * c)
#   p_value_dir: directional selection p-value
#   p_value_stab: stabilizing selection p-value
#   v_perms: vector of permutated v’s -- length = n_perm

v_test_nonparametric <- function(parent1, 
                                 parent2,
                                 F2, 
                                 n_perm = 10000) {
  
  ### Calculated spread of F2 ----
  F2_mean <- mean(F2)
  spread_F2 <- abs(F2 - F2_mean)
  
  ### Calculate spread of parental lines ----
  spread_par <- vapply(seq_along(parent1), function(i) {
    pair_mean <- mean(c(parent1[i], parent2[i]))
    abs(c(parent1[i], parent2[i]) - pair_mean)
  }, numeric(2))
  spread_par <- as.numeric(spread_par)
  
  # Observed KW statistic comparing two distributions
  obs_kw <- kruskal.test(list(spread_par, spread_F2))$statistic

  # Permutation of KW statistic
  combined <- c(spread_par, spread_F2)
  n_par <- length(spread_par)
  n_all <- length(combined)
  perm_stats <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    idx <- sample(n_all)
    group_par <- combined[idx[1:n_par]]
    group_f2  <- combined[idx[-(1:n_par)]]
    perm_stats[i] <- kruskal.test(list(group_par, group_f2))$statistic
  }
  
  ### p-value calculation ----
  # Count fraction of permutated KW with greater deviation than observed KW
  p_value_dir <- mean(perm_stats >= obs_kw)
  p_value_stab <- mean(perm_stats <= obs_kw)
  
  # Return a list of the output values
  list(obs_kw = obs_kw,
       null_kw = perm_stats,
       p_value_dir = p_value_dir,
       p_value_stab = p_value_stab)
  
} ### End of function -----



# Function: epistasis ----------------------------------------------------------
# Description: Calculate epistasis adapted from Kern et al. 2021
# Inputs: 
#   parent1, parent2, F2: numeric vectors of the expression values
#   n_perm: number of permutations -- defaults to 10000
# Outputs: epistasis
#   epistasis: delta ca
#   t: test statistic
#   p-value: p-value 
#   t_perms:vector of permutated t’s -- length = n_perm

epistasis <- function(parent1, 
                      parent2,
                      F2, 
                      n_perm = 10000) {
  
  # Calculate n, means, and variance
  nf2 <- length(F2); n1 <- length(parent1); n2 <- length(parent2)
  mf2 <- mean(F2); m1 <- mean(parent1); m2 <- mean(parent2)
  vf2 <- var(F2); v1 <- var(parent1); v2 <- var(parent2)
  
  # Calculate delta 
  delta <- mf2 - (m1 + m2)/2
  
  # Squared standard error of the mean
  ssem <- vf2/nf2 + (v1/n1 + v2/n2)/4
  
  # Test statistic
  t <- delta/sqrt(ssem)
  
  # Permutation of statistic
  combined <- c(parent1, parent2, F2)
  N <- length(combined)
  t_perms  <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    
    # Reshuffle samples
    permuted <- combined[sample(N)]
    
    # Create new groups
    p1_perm <- permuted[1:n1]
    p2_perm <- permuted[(n1 + 1):(n1 + n2)]
    f2_perm <- permuted[-(1:(n1 + n2))]
    
    # Re-calculate mean and variances
    m1_perm  <- mean(p1_perm); m2_perm  <- mean(p2_perm); mf2_perm <- mean(f2_perm)
    v1_perm <- var(p1_perm); v2_perm <- var(p2_perm); vf2_perm <- var(f2_perm)
    
    # Calculate detla perm
    delta_perm <- mf2_perm - (m1_perm + m2_perm)/2
    
    # SSEM_perm calc
    ssem_perm  <- vf2_perm/nf2 + (v1_perm/n1 + v2_perm/n2)/4
    
    # t_perm = delta_perm / sqrt(SSEM_perm)
    t_perms[i] <- delta_perm / sqrt(ssem_perm)
    
  }
  
  # Two‐sided permutation p-value: |t_perm| ≥ |t_obs|
  p_value <- mean(abs(t_perms) >= abs(t))
  
  # Return results
  list(
    delta = delta,
    t = t,
    p_value = p_value,
    t_perms = t_perms
  )
  
  
} ### End of function -----
