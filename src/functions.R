# ------------------------------------------------------------------------------
# Functions for v-test
# TS O'Leary
# ------------------------------------------------------------------------------

# Function: v_test_nonparametric -----------------------------------------------
# Description: Fraser’s variance test for selection -- nonparametric test
#    adapted from Kern et al. 2021
# Inputs: 
#   parent1, parent2, F2: numeric vectors of the expression values
#   n_perm: number of permutations -- defaults to 10000
# Outputs: 
#   obs_kw: observed Kruskal-Wallis test statistic
#   p_value: of K-W test
#   selection_type: directional or stablizing
#   med_par_spread: Median parental spread
#   med_f2_spread: median F2 spread
#   null_kw: permuted Kruskal-Wallis test statistics

v_test_nonparametric <- function(parent1, 
                                 parent2,
                                 F2, 
                                 n_perm = 10000) {
  
  ### Calculated spread of F2 ----
  F2_mean <- mean(F2)
  spread_F2 <- abs(F2 - F2_mean)
  
  ### Calculate spread of parental lines via all non-repeating pairings ----
  m <- length(parent1)
  spread_par <- unlist(lapply(seq_len(m), function(k) {
    idx2 <- ((seq_len(m) + k - 2) %% m) + 1
    p1_k <- parent1
    p2_k <- parent2[idx2]
    pair_m <- (p1_k + p2_k) / 2
    c(abs(p1_k - pair_m), abs(p2_k - pair_m))
  }))
  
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
  p_value <- mean(perm_stats >= obs_kw)
  
  # decide stabilizing vs directional by median of the spread values
  med_par_spread <- median(spread_par)
  med_f2_spread  <- median(spread_F2)
  selection_type <- ifelse(med_par_spread < med_f2_spread, 
                           "stabilizing", "directional")
  
  # Return a list of the output values
  list(
    obs_kw = obs_kw,
    p_value = p_value,
    selection_type = selection_type,
    med_par_spread = med_par_spread,
    med_f2_spread = med_f2_spread,
    null_kw = perm_stats
  )
  
} ### End of function -----

# Function: epistasis ----------------------------------------------------------
# Description: Calculate epistasis adapted from Kern et al. 2021
# Inputs: 
#   parent1, parent2, F2: numeric vectors of the expression values
#   n_perm: number of permutations -- defaults to 10000
# Outputs: epistasis
#   mean_f2, mean_sk, mean_vt: means of F2, SK, and VT lines
#   delta: delta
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
    mean_f2 = mf2,
    mean_sk = m1,
    mean_vt = m2,
    delta = delta,
    t = t,
    p_value = p_value,
    t_perms = t_perms
  )
  
  
} ### End of function -----
