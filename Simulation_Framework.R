# ==============================================================================
# Project: Evaluating empirical calibration of P-values under unmeasured confounding 
#          bias: a simulation study and real-world application
# Journal: Journal of Clinical Epidemiology (2026)
# Author: Mengyao Wang (Fudan University)
# Description: 
#   Unified simulation framework to evaluate empirical P-value calibration.
#   Scenarios:
#     - S1: Ideal U-comparability (Fixed params)
#     - S2: Realistic U-comparability (Random params)
#     - S3: Violation of U-comparability (Random params, No U effect on Z)
#     - S4a/b: Mixed Scenarios (Partial violations)
# dependencies: EmpiricalCalibration, writexl, truncnorm, dplyr
# ==============================================================================

if (!require("EmpiricalCalibration")) install.packages("EmpiricalCalibration")
if (!require("writexl")) install.packages("writexl")
if (!require("truncnorm")) install.packages("truncnorm")
if (!require("dplyr")) install.packages("dplyr")

library(EmpiricalCalibration)
library(writexl)
library(truncnorm)
library(dplyr)

# ==============================================================================
# Core Simulation Function
# ==============================================================================

#' Run Simulation for a Specific Scenario
#'
#' @param nSim Number of simulation repetitions.
#' @param N Sample size.
#' @param numnc Vector of negative control counts to evaluate.
#' @param beta.AY True causal effect of Exposure A on Outcome Y.
#' @param confounding_strength Strength of confounding ("mild" or "strong").
#' @param polarity Direction of unmeasured confounding ("positive" or "negative").
#' @param confounder_dist Distribution of unmeasured confounder U ("normal" or "bernoulli").
#' @param scenario Scenario type: "S1" (Ideal), "S2" (Realistic), "S3" (Violation), 
#'                 "S4a" (30% Violation), "S4b" (70% Violation).
#'
#' @return A list containing main results and descriptive statistics.
run_simulation <- function(nSim, N, numnc, beta.AY,
                           confounding_strength, 
                           polarity,            
                           confounder_dist,
                           scenario) {
  
  set.seed(101) # Ensure reproducibility
  
  # --- Setup Result Containers ---
  max_ncs <- max(numnc[numnc > 0])
  
  # Initialize matrices to store metrics across simulations
  p_values_matrix <- matrix(NA, ncol = length(numnc), nrow = nSim)
  bias_matrix     <- matrix(NA, ncol = length(numnc), nrow = nSim)
  sd_matrix       <- matrix(NA, ncol = length(numnc), nrow = nSim)
  
  colnames(p_values_matrix) <- paste0("P.", numnc)
  colnames(bias_matrix)     <- paste0("Bias.", numnc)
  colnames(sd_matrix)       <- paste0("SD.", numnc)
  
  desc_stats_matrix <- matrix(NA, ncol = 7, nrow = nSim)
  colnames(desc_stats_matrix) <- c("P_Y_pct", "P_A_pct", "P_Zi_pct",
                                   "Corr_X_A", "Corr_U_A", "Corr_X_Zi", "Corr_U_Zi")
  
  # --- Define Violation Logic ---
  violation_prop <- switch(scenario,
                           "S1" = 0, "S2" = 0, "S3" = 1, "S4a" = 0.3, "S4b" = 0.7)
  
  # Determine invalid indices
  num_invalid_ncs <- round(max_ncs * violation_prop)
  invalid_nc_indices <- if(num_invalid_ncs > 0) sample(1:max_ncs, num_invalid_ncs) else integer(0)
  
  # --- Simulation Loop ---
  for (i in 1:nSim) {
    if (i %% 100 == 0) message(sprintf("  -> Sim %d/%d (%s)", i, nSim, scenario))
    
    # Define limits
    limits <- if (confounding_strength == "mild") c(0.2, 0.5) else c(0.2, 0.7)
    
    # --------------------------------------------------------------------------
    # STEP 1: Parameter Generation
    # --------------------------------------------------------------------------
    if (scenario == "S1") {
      beta_0A <- 0.9; beta_0Z <- 0.9; beta_0Y <- -2.3
      beta_XA <- 0.3; beta_UA <- 0.3; beta_XY <- 0.3
      betaUY  <- if (polarity == "negative") -0.3 else 0.3
    } else {
      # S2, S3, S4 use identical logic here
      beta_0A <- 0.9; beta_0Z <- -0.4; beta_0Y <- -2.3
      beta_XA <- runif(1, limits[1], limits[2]) 
      beta_UA <- runif(1, limits[1], limits[2]) 
      beta_XY <- runif(1, limits[1], limits[2]) 
      betaUY_val <- runif(1, limits[1], limits[2]) 
      betaUY <- if (polarity == "negative") -betaUY_val else betaUY_val
    }
    
    # --------------------------------------------------------------------------
    # STEP 2: Covariate Generation
    # --------------------------------------------------------------------------
    X <- rnorm(N, 0, 1)
    if (confounder_dist == "bernoulli") {
      U <- rbinom(N, 1, 0.5)
    } else { 
      U <- rtruncnorm(N, a=-2, b=2, mean=0, sd=1)
    }
    
    # --------------------------------------------------------------------------
    # STEP 3: Exposure and Outcome Generation
    # --------------------------------------------------------------------------
    A <- rbinom(N, 1, plogis(beta_0A + beta_XA * X + beta_UA * U))
    Y <- rbinom(N, 1, plogis(beta_0Y + beta_XY * X + betaUY * U + beta.AY * A))
    
    # --------------------------------------------------------------------------
    # STEP 4: Analysis of Exposure A
    # --------------------------------------------------------------------------
    m1 <- glm(Y ~ A + X, family = "binomial")
    beta_hat_A <- coef(m1)[2]
    se_A <- tryCatch(sqrt(vcov(m1)[2, 2]), error = function(e) NA)
    p_uncalibrated <- tryCatch(coef(summary(m1))[2, 4], error = function(e) NA)
    
    p_values_matrix[i, "P.0"] <- p_uncalibrated
    bias_matrix[i, "Bias.0"]  <- beta_hat_A - beta.AY
    sd_matrix[i, "SD.0"]      <- se_A
    
    # --------------------------------------------------------------------------
    # STEP 5: Negative Controls
    # --------------------------------------------------------------------------
    B.all <- matrix(NA, ncol = 2, nrow = max_ncs)
    Z_matrix <- matrix(NA, nrow = N, ncol = max_ncs)
    
    for (j in 1:max_ncs) {
      is_invalid <- j %in% invalid_nc_indices
      
      if (scenario == "S1") {
        # Fixed Params
        beta_XZ <- 0.3
        real_beta_UZ <- 0.3
        
      } else {
        # Random Params
        # 1. beta_XZ: Everyone draws this
        beta_XZ <- runif(1, limits[1], limits[2]) 
        
        # 2. beta_UZ: 
        if (scenario == "S3") {
          # S3 Logic: DO NOT DRAW UZ. 
          # This ensures we don't consume a random number.
          real_beta_UZ <- 0
          
        } else {
          # S2 and S4 Logic: ALWAYS DRAW UZ.
          # Even if invalid (S4), we consume the random number first.
          raw_beta_UZ <- runif(1, limits[1], limits[2])
          
          if (grepl("S4", scenario) && is_invalid) {
            real_beta_UZ <- 0 # Invalid in S4 -> Effect is 0
          } else {
            real_beta_UZ <- raw_beta_UZ # Valid in S2/S4 -> Use drawn value
          }
        }
      }
      
      # Generate Z
      lin_pred_Z <- beta_0Z + beta_XZ * X
      if (real_beta_UZ != 0) lin_pred_Z <- lin_pred_Z + real_beta_UZ * U
      
      Z <- rbinom(N, 1, plogis(lin_pred_Z))
      Z_matrix[, j] <- Z
      
      # Fit NC model
      m_nc <- glm(Y ~ Z + X, family = "binomial")
      B.all[j, 1] <- coef(m_nc)[2]
      B.all[j, 2] <- sqrt(vcov(m_nc)[2, 2])
    }
    
    # --------------------------------------------------------------------------
    # STEP 6: Stats & Calibration
    # --------------------------------------------------------------------------
    desc_stats_matrix[i, ] <- c(
      mean(Y, na.rm=TRUE) * 100,
      mean(A, na.rm=TRUE) * 100,
      mean(Z_matrix, na.rm=TRUE) * 100,
      tryCatch(cor(X, A), error=function(e) NA), 
      tryCatch(cor(U, A), error=function(e) NA),
      mean(apply(Z_matrix, 2, function(z) tryCatch(cor(X, z), error=function(e) NA))),
      mean(apply(Z_matrix, 2, function(z) tryCatch(cor(U, z), error=function(e) NA)))
    )
    
    nc_subset_sizes <- numnc[numnc > 0]
    for(k in nc_subset_sizes) {
      nc_data <- B.all[1:k, , drop = FALSE]
      tryCatch({
        null_dist <- fitNull(nc_data[, 1], nc_data[, 2])
        calibrated_p <- calibrateP(null_dist, beta_hat_A, se_A)
        calibrated_bias <- (beta_hat_A - null_dist["mean"]) - beta.AY
        calibrated_sd <- sqrt(null_dist["sd"]^2 + se_A^2)
        
        p_values_matrix[i, paste0("P.", k)] <- calibrated_p
        bias_matrix[i, paste0("Bias.", k)]  <- calibrated_bias
        sd_matrix[i, paste0("SD.", k)]      <- calibrated_sd
      }, error = function(e) { })
    }
  } # End Sim Loop
  
  # Return Results
  main_results <- data.frame(
    No.NCs = paste0(numnc, " NCs"),
    rejection.rate = round(colMeans(p_values_matrix <= 0.05, na.rm = TRUE), 3),
    Bias = round(colMeans(bias_matrix, na.rm = TRUE), 3),
    SD = round(colMeans(sd_matrix, na.rm = TRUE), 3)
  )
  
  desc_summary <- data.frame(
    Metric = colnames(desc_stats_matrix),
    Mean = round(colMeans(desc_stats_matrix, na.rm = TRUE), 3),
    SD = round(apply(desc_stats_matrix, 2, sd, na.rm = TRUE), 3)
  )
  
  return(list(Main = main_results, Desc = desc_summary))
}

# ==============================================================================
# Execution Parameters
# ==============================================================================

# 1. Output Setup
output_dir <- "Simulation_Results"
if (!dir.exists(output_dir)) dir.create(output_dir)

# 2. Parameter Grid
scenarios <- c("S1", "S2", "S3", "S4a", "S4b") 
Ns <- c(2000, 5000, 20000)
beta.AYs <- c(0, 0.1, 0.3)
confounding_strengths <- c("mild", "strong") 
polarities <- c("positive", "negative")
confounder_dists <- c("normal") 
numnc <- c(0, 5, 10, 15, 30, 50) 
nSim <- 1000 

# 3. Main Execution Loop
message("--- Starting Unified Simulation Run ---")

for (scen in scenarios) {
  for (strength in confounding_strengths) {
    for (pol in polarities) {
      for (dist in confounder_dists) { 
        for (beta in beta.AYs) {
          for (N in Ns) {
            
            file_name <- sprintf("%s/%s_N%d_Beta%.2f_%s_%s_%s.xlsx", 
                                 output_dir, scen, N, beta, strength, pol, dist)
            
            if (!file.exists(file_name)) {
              message(sprintf("Running: %s | N=%d | Beta=%.2f | %s | %s | %s", 
                              scen, N, beta, strength, pol, dist))
              
              res <- run_simulation(nSim = nSim, N = N, numnc = numnc, 
                                    beta.AY = beta, 
                                    confounding_strength = strength, 
                                    polarity = pol, 
                                    confounder_dist = dist,
                                    scenario = scen)
              
              write_xlsx(list("主要结果_拒绝率与偏倚" = res$Main, 
                              "描述性统计_比例与相关系数" = res$Desc), 
                         path = file_name)
            } else {
              message(sprintf("Skipping existing: %s", file_name))
            }
          }
        }
      }
    }
  }
}

message("--- All simulations completed successfully ---")