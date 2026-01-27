PPROTECT_sample_sizes.R
================
Michelle Clements
2026-01-27 08:30:50.376907

R version 4.5.2 (2025-10-31 ucrt)

``` r
# *************************************************************************
# load packages -----------------------------------------------------------
# *************************************************************************

library(MASS) # for the matrix calculations
library(gtools) # for permutations
```

    ## 
    ## Attaching package: 'gtools'

    ## The following object is masked _by_ '.GlobalEnv':
    ## 
    ##     logit

``` r
library(tidyverse) # load after MASS so select is from dplyr


# *************************************************************************
# function to calcualate performance for given sample size ----------------
# *************************************************************************

PRACTICAL_Normal <- function(mu, sigma, Ns, n_sim, M, 
                             high_good = TRUE, 
                             group_alloc = NULL, 
                             margin = 0.05, 
                             transform = NULL) {
  n_groups <- nrow(M)         # Number of groups (rows in M)
  n_drugs <- length(mu)       # Number of drugs (should match M columns)
  
  # Validate M dimensions
  if (ncol(M) != n_drugs) {
    stop("M must have one column per drug in mu")
  }
  
  # Validate group allocation vector if provided
  if (!is.null(group_alloc)) {
    if (length(group_alloc) != n_groups) {
      stop("group_alloc must be of length equal to n_groups")
    }
    if (abs(sum(group_alloc) - 1) > 1e-6) {
      stop("group_alloc must sum to 1")
    }
  }
  
  # transform mus
  mu_orig = mu
  if (is.null(transform)) {
    mu_transform <- mu
    message("No transform")
  } else if (transform == "ln") {
    mu_transform <- log(mu)
    message("ln transform")
  }
  
  
  all_results <- list()  # To store results across different N values
  
  for (N in Ns) {
    # Allocate participants to groups
    if (is.null(group_alloc)) {
      group_size <- floor(N / n_groups)
      group_sizes <- rep(group_size, n_groups)
    } else {
      group_sizes <- floor(N * group_alloc)
    }
    
    N_used <- sum(group_sizes)  # Actual total sample size used
    
    # Generate group IDs for each participant
    group_ids <- rep(1:n_groups, times = group_sizes)
    
    # Balanced drug assignment within each group
    assign_drugs <- function(group, n) {
      available <- which(M[group, ] == 1)  # Drugs available to this group
      reps <- floor(n / length(available))  # Equal split across drugs
      remainder <- n %% length(available)   # Leftover assignments
      assigned <- rep(available, each = reps)  # Core balanced assignments
      if (remainder > 0) {
        assigned <- c(assigned, sample(available, remainder))  # Fill leftovers
      }
      sample(assigned)  # Shuffle for randomness
    }
    
    # Assign drugs to all participants by group, ensuring balanced coverage
    drug_ids <- unlist(mapply(assign_drugs, 1:n_groups, group_sizes, SIMPLIFY = FALSE))
    
    # Create model matrix for drug and group effects (no intercept)
    X <- model.matrix(~ 0 + factor(drug_ids) + factor(group_ids))
    
    # Expected outcome based on true drug means after transformation (no random noise yet)
    y_mean <- mu_transform[drug_ids]
    
    # Least squares estimate of fixed effects: β̂ = (X'X)^(-1) X'y
    XtX_inv <- solve(t(X) %*% X)
    beta_hat_mean <- XtX_inv %*% t(X) %*% y_mean  # Expected estimate vector
    
    # Covariance matrix of β̂ assuming known sigma²
    beta_cov <- sigma^2 * XtX_inv
    
    # Simulate n_sim draws of drug effect estimates under the linear model
    beta_sims <- mvrnorm(n_sim, mu = beta_hat_mean, Sigma = beta_cov)
    
    # Extract only the drug effect columns from simulated betas
    beta_drug_sims <- beta_sims[, grep("drug_ids", colnames(X))]
    
    # ---- 🔍 SELECTION LOOP PER SIMULATION & GROUP ----
    
    selected_means <- matrix(NA, nrow = n_sim, ncol = n_groups)  # Storage for selected true effects
    
    for (g in 1:n_groups) {
      available <- which(M[g, ] == 1)  # Drugs available to group g
      for (s in 1:n_sim) {
        ests <- beta_drug_sims[s, available]  # Estimated effects for available drugs
        # Select best drug index based on direction (high good or low good)
        best_idx <- if (high_good) which.max(ests) else which.min(ests)
        # Store the true mean of the selected drug on the natural (original) scale
        selected_means[s, g] <- mu_orig[available[best_idx]]
      }
    }
    
    # ---- 🔍 Average across groups per simulation ----
    
    selected_avg <- rowMeans(selected_means)  # One number per simulation: mean selected value across groups on original scale
    
    # ---- RANDOM BASELINE FOR COMPARISON ----
    
    # Compute random means with proper group weighting
    random_means <- replicate(n_sim, {
      rand <- sapply(1:n_groups, function(g) {
        available <- which(M[g, ] == 1)
        mu_orig[sample(available, 1)] # on original scale
      })
      if (is.null(group_alloc)) {
        mean(rand)
      } else {
        sum(rand * group_alloc)
      }
    })
    
    # ---- TRUE BENCHMARK VALUES (PER GROUP) ----
    
    group_best <- apply(M, 1, function(row) {
      vals <- mu_orig[which(row == 1)] # on original scale
      if (high_good) max(vals) else min(vals)
    })
    
    group_worst <- apply(M, 1, function(row) {
      vals <- mu_orig[which(row == 1)] # on original scale
      if (high_good) min(vals) else max(vals)
    })
    
    group_mean <- apply(M, 1, function(row) mean(mu_orig[which(row == 1)]))
    
    mean_best <- mean(group_best)
    mean_worst <- mean(group_worst)
    mean_group_avg <- mean(group_mean)
    
    # ---- PERFORMANCE COMPARISONS ----
    
    better_than_rand <- mean(if (high_good) selected_avg > random_means else selected_avg < random_means)
    
    # Calculate whether each selected value is within margin of that group's true best
    within_margin_matrix <- matrix(NA, nrow = n_sim, ncol = n_groups)
    for (g in 1:n_groups) {
      group_best_val <- group_best[g]
      within_margin_matrix[, g] <- abs(selected_means[, g] - group_best_val) < margin
    }
    
    # Average within each simulation (i.e., across groups), then average across sims
    within_margin <- mean(within_margin_matrix)
    
    # Proportion of gain over random
    prop_gain_random <- (selected_avg - random_means) / (mean_best - mean(random_means))
  
    
    # ---- AGGREGATE RESULTS ----
    
      # Return overall summary for this N
      all_results[[as.character(N)]] <- data.frame(
        prop_gain_from_random = round(mean(prop_gain_random), 5),
        within_margin = round(within_margin, 5)
      ) 
    
  }
  
  return(bind_rows(all_results))  # Combine all N results into a single data frame
}


# *************************************************************************
# simulation parameters ---------------------------------------------------
# *************************************************************************

# total sample size
Ns <- 800

# names of drugs
drug_names <- c("Aminopenicillin or benpen",
                "1G/2G cephalosporin",
                "Macrolide",
                "Aminopen or benpen + macrolide",
                "1G/2G cephalosporin + macrolide",
                "Clindamycin + macrolide", 
                "Ceftriaxone + macrolide + metronidazole"
)

# Proportional allocation to each pattern (must sum to 1)
group_alloc <- c(0.65, 0.2, 0.08, 0.07)

# assignment of drugs to patterns
M <- matrix(c(
  1, 1, 1, 1, 1, 1, 1,  # pattern 1
  0, 0, 0, 1, 1, 1, 1,  # pattern 2
  0, 1, 1, 0, 1, 1, 1,  # pattern 3
  0, 0, 1, 0, 0, 1, 0  # pattern 4
), nrow = 4, byrow = TRUE)

# assumed true median latency (days) in table 5. Median appropriate as log-transformed
mu1_natural <- c(3.8, 4.2, 4.6, 5.1, 5.6, 6.2, 6.8)

# assumed true sd - from previous data. on transformed scale
sigma <- 1.41 

# loss-to-follow-up conservatively 5%
LTFU <- 0.05

# number of simulations to run
n_sim <- 100000

# set seed - nsims are high so doesn't make much differece
set.seed(3949)

# *************************************************************************
# # MAIN CALCULATON -------------------------------------------------------
# *************************************************************************

PRACTICAL_Normal(
  mu = mu1_natural, # on natural scale
  sigma = sigma, 
  Ns = Ns*(1-LTFU), # sample size incorporating LTFU
  n_sim = n_sim, 
  M = M,
  high_good = T,
  margin = 0.63, 
  group_alloc = group_alloc, 
  transform = "ln"
)%>% 
  pivot_longer(everything())
```

    ## ln transform

    ## # A tibble: 2 × 2
    ##   name                  value
    ##   <chr>                 <dbl>
    ## 1 prop_gain_from_random 0.808
    ## 2 within_margin         0.908

``` r
# *************************************************************************
# sens analysis 1: permuting latencies between arms -------------------------
# *************************************************************************

# get a list of 1000 different permutations of treatments
all_perms <- gtools::permutations(7, 7)
dim(all_perms)
```

    ## [1] 5040    7

``` r
# sample nperms and assign the treatments to these
nperms <- 1000
idx <- sample(seq_len(nrow(all_perms)), nperms, replace = FALSE)
perm_index <- split(all_perms[idx, ], seq_len(nperms))

# apply to all premutations
# reduce nperms for it to run quicker but estimates will be less stable
# nsim reduced here with preference of sampling more scenarios - results are the same left as above
# suppress messages so don't get loads of 'ln transform'
a <- Sys.time()
res_list <- purrr::map(
  perm_index,
  ~ suppressMessages(
    PRACTICAL_Normal(
      mu = mu1_natural[.x],
      sigma = sigma,
      Ns = Ns*(1-LTFU),
      n_sim = 1000, 
      M = M,
      high_good = TRUE,
      margin = 0.63,
      group_alloc = group_alloc,
      transform = "ln"
    )
  )
)

Sys.time()- a
```

    ## Time difference of 1.169249 mins

``` r
# get out prop gain
prop_gain <- purrr::map_dbl(
  res_list,
  ~ .x$prop_gain_from_random
)

# median
median(prop_gain)
```

    ## [1] 0.812165

``` r
# 95% CI
quantile(prop_gain, c(0.05, 0.95))
```

    ##        5%       95% 
    ## 0.7286765 0.8729120

``` r
# *************************************************************************
# sens analysis 2: % in each pattern --------------------------------------
# *************************************************************************

# 55 in pattern 1 instead of 65 - moving to pattern 2
PRACTICAL_Normal(
  mu = mu1_natural, # on natural scale
  sigma = sigma, 
  Ns = Ns*(1-LTFU), 
  n_sim = n_sim, 
  M = M,
  high_good = T,
  margin = 0.63, 
  group_alloc = c(0.65-0.1, 0.2+0.1, 0.08, 0.07), 
  transform = "ln") %>% 
  pivot_longer(everything())
```

    ## ln transform

    ## # A tibble: 2 × 2
    ##   name                  value
    ##   <chr>                 <dbl>
    ## 1 prop_gain_from_random 0.796
    ## 2 within_margin         0.909

``` r
# 55 in pattern 1 instead of 65 - moving to pattern 3 and 4
PRACTICAL_Normal(
  mu = mu1_natural, # on natural scale
  sigma = sigma, 
  Ns = Ns*(1-LTFU), 
  n_sim = n_sim, 
  M = M,
  high_good = T,
  margin = 0.63,
  group_alloc = c(0.65-0.1, 0.2, 0.08+0.05, 0.07+0.05), 
  transform = "ln") %>% pivot_longer(everything())
```

    ## ln transform

    ## # A tibble: 2 × 2
    ##   name                  value
    ##   <chr>                 <dbl>
    ## 1 prop_gain_from_random 0.804
    ## 2 within_margin         0.906

``` r
# *************************************************************************
# sens analysis 3 - shrinking effect sizes ---------------------------------
# *************************************************************************

# shrinkage factor (smaller = more shrinkage). shrink towards median
alpha <- 0.85   
# create shrunk estimates
mu1_natural_sens <- median(mu1_natural) + alpha * (mu1_natural - median(mu1_natural))
mu1_natural_sens
```

    ## [1] 3.995 4.335 4.675 5.100 5.525 6.035 6.545

``` r
# range previously
max(mu1_natural) - min(mu1_natural)
```

    ## [1] 3

``` r
# new range
max(mu1_natural_sens) - min(mu1_natural_sens)
```

    ## [1] 2.55

``` r
PRACTICAL_Normal(
  mu = mu1_natural_sens, # on natural scale
  sigma = sigma, 
  Ns = Ns*(1-LTFU),
  n_sim = n_sim, 
  M = M,
  high_good = T,
  margin = 0.63, # selecting one of the top two drug for most participants
  group_alloc = group_alloc, 
  transform = "ln")%>% pivot_longer(everything())
```

    ## ln transform

    ## # A tibble: 2 × 2
    ##   name                  value
    ##   <chr>                 <dbl>
    ## 1 prop_gain_from_random 0.764
    ## 2 within_margin         0.874
