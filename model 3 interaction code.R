################################################################################
# MODEL 3: BMI × TOBACCO INTERACTION
# No GWG
# Run after your existing script
################################################################################

library(MASS)
library(sandwich)
library(lmtest)
library(data.table)

################################################################################
# 1. Check existing objects and confirm ch probes were already removed
################################################################################

stopifnot(
  exists("M_mat"),
  exists("pheno_analysis"),
  exists("annot"),
  is.matrix(M_mat),
  is.numeric(M_mat),
  !is.null(rownames(M_mat)),
  nrow(M_mat) > 0,
  !anyDuplicated(rownames(M_mat)),
  !anyDuplicated(colnames(M_mat)),
  !anyDuplicated(pheno_analysis$Subject),
  identical(
    colnames(M_mat),
    as.character(pheno_analysis$Subject)
  )
)

if (any(grepl("^ch", rownames(M_mat), ignore.case = TRUE))) {
  stop("ch probes are still present. Run your existing ch-filter block first.")
}

cat("Confirmed: no ch probes remain.\n")

################################################################################
# 2. Free memory by removing redundant intermediate objects
#    Keep previous result tables, original data, and annotation.
################################################################################

rm(
  list = intersect(
    c(
      "mvalue_matrix", "DNAm_analysis", "ind.res1",
      "test_data", "fit_test", "test_results"
    ),
    ls(envir = .GlobalEnv)
  ),
  envir = .GlobalEnv
)

gc()

################################################################################
# 3. Prepare phenotype data using the same participants
################################################################################

pheno3 <- as.data.frame(pheno_analysis)[, c(
  "Subject", "PrepregBMI", "TOBGROUP",
  "MaternalAge", "Hollingshead"
), drop = FALSE]

stopifnot(
  !anyNA(pheno3),
  is.numeric(pheno3$PrepregBMI),
  is.numeric(pheno3$MaternalAge),
  all(is.finite(pheno3$PrepregBMI)),
  all(is.finite(pheno3$MaternalAge)),
  all(as.character(pheno3$TOBGROUP) %in% c("0", "1")),
  all(as.character(pheno3$Hollingshead) %in% c("0", "1"))
)

# Same reference categories as your previous model
pheno3$TOBGROUP <- factor(
  as.character(pheno3$TOBGROUP),
  levels = c("0", "1")
)

pheno3$Hollingshead <- factor(
  as.character(pheno3$Hollingshead),
  levels = c("0", "1")
)

contrasts(pheno3$TOBGROUP) <- contr.treatment(c("0", "1"))
contrasts(pheno3$Hollingshead) <- contr.treatment(c("0", "1"))

# Center BMI so the tobacco coefficient refers to the mean BMI
BMI_mean3 <- mean(pheno3$PrepregBMI)
pheno3$BMI_c <- pheno3$PrepregBMI - BMI_mean3

cat("Participants:", nrow(pheno3), "\n")
cat("Probes:", nrow(M_mat), "\n")
cat("Mean BMI:", BMI_mean3, "\n")
print(table(pheno3$TOBGROUP))

# Check that the interaction model is estimable
design3 <- model.matrix(
  ~ BMI_c * TOBGROUP + MaternalAge + Hollingshead,
  data = pheno3
)

stopifnot(
  qr(design3)$rank == ncol(design3),
  nrow(design3) > ncol(design3)
)

################################################################################
# 4. Robust regression function
#    Same rlm + HC0 + asymptotic z tests as your previous model
################################################################################

result_names3 <- c(
  "BMI_BETA", "BMI_SE", "BMI_P_VAL",
  "Tobacco_BETA", "Tobacco_SE", "Tobacco_P_VAL",
  "Interaction_BETA", "Interaction_SE", "Interaction_P_VAL"
)

RLMtest3 <- function(y, phenotype) {
  
  tryCatch(
    {
      if (any(!is.finite(y))) {
        stop("Missing or non-finite M-values")
      }
      
      dat <- phenotype
      dat$Mvalue <- as.numeric(y)
      
      mod <- MASS::rlm(
        Mvalue ~ BMI_c * TOBGROUP + MaternalAge + Hollingshead,
        data = dat,
        maxit = 200,
        na.action = na.fail
      )
      
      if (!isTRUE(mod$converged)) {
        stop("Model did not converge")
      }
      
      cf <- lmtest::coeftest(
        mod,
        vcov. = sandwich::vcovHC(mod, type = "HC0"),
        df = Inf
      )
      
      estimates <- cf[
        c("BMI_c", "TOBGROUP1", "BMI_c:TOBGROUP1"),
        c("Estimate", "Std. Error", "Pr(>|z|)"),
        drop = FALSE
      ]
      
      if (any(!is.finite(estimates))) {
        stop("Non-finite model results")
      }
      
      list(
        values = as.vector(t(estimates)),
        status = "OK"
      )
    },
    
    error = function(e) {
      list(
        values = rep(NA_real_, 9),
        status = paste("Error:", conditionMessage(e))
      )
    },
    
    # Match your previous treatment of warnings:
    # flag the probe and return NA results.
    warning = function(w) {
      list(
        values = rep(NA_real_, 9),
        status = paste("Warning:", conditionMessage(w))
      )
    }
  )
}

################################################################################
# 5. Run the interaction EWAS
#    Use M_mat directly to avoid making another large transposed matrix.
################################################################################

n_probes3 <- nrow(M_mat)

results3 <- matrix(
  NA_real_,
  nrow = n_probes3,
  ncol = length(result_names3),
  dimnames = list(NULL, result_names3)
)

status3 <- character(n_probes3)

for (i3 in seq_len(n_probes3)) {
  
  fit3 <- RLMtest3(
    y = M_mat[i3, ],
    phenotype = pheno3
  )
  
  results3[i3, ] <- fit3$values
  status3[i3] <- fit3$status
  
  if (i3 %% 10000L == 0L || i3 == n_probes3) {
    cat("Completed", i3, "of", n_probes3, "probes\n")
  }
}

ALL.RES.MODEL3 <- data.frame(
  probeID = rownames(M_mat),
  results3,
  Status = status3,
  stringsAsFactors = FALSE
)

rm(results3, status3, fit3)
gc()

################################################################################
# 6. Multiple-testing correction separately for each term
################################################################################

for (term3 in c("BMI", "Tobacco", "Interaction")) {
  
  p3 <- ALL.RES.MODEL3[[paste0(term3, "_P_VAL")]]
  
  ALL.RES.MODEL3[[paste0(term3, "_FDR")]] <-
    p.adjust(p3, method = "BH", n = n_probes3)
  
  ALL.RES.MODEL3[[paste0(term3, "_Bonferroni")]] <-
    p.adjust(p3, method = "bonferroni", n = n_probes3)
}

################################################################################
# 7. Save raw results before annotation
################################################################################

dir.create(
  "Results/Model3",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  ALL.RES.MODEL3,
  "Results/Model3/BAMBAM_Model3_All_Results.csv"
)

################################################################################
# 8. Add your existing annotation using full probe IDs
################################################################################

stopifnot(
  "probeID" %in% names(annot),
  !anyDuplicated(annot$probeID)
)

idx3 <- match(ALL.RES.MODEL3$probeID, annot$probeID)

print(table(Annotation_matched = !is.na(idx3)))

if (all(is.na(idx3))) {
  stop("No annotation matches. Raw Model 3 results have been saved.")
}

matched_annot3 <- annot[
  idx3,
  setdiff(names(annot), "probeID"),
  drop = FALSE
]

rownames(matched_annot3) <- NULL

ALL.RES.MODEL3 <- cbind(ALL.RES.MODEL3, matched_annot3)

ALL.RES.MODEL3$Annotation_matched <- !is.na(idx3)
ALL.RES.MODEL3$Genome_build <- "hg38"
ALL.RES.MODEL3$CpG <- sub("_.*$", "", ALL.RES.MODEL3$probeID)

################################################################################
# 9. Extract interaction hits
################################################################################

# FDR-significant interactions
INTERACTION.FDR.RES <- ALL.RES.MODEL3[
  which(ALL.RES.MODEL3$Interaction_FDR < 0.05),
  ,
  drop = FALSE
]

INTERACTION.FDR.RES <- INTERACTION.FDR.RES[
  order(INTERACTION.FDR.RES$Interaction_P_VAL),
  ,
  drop = FALSE
]

# Suggestive interactions: unadjusted p < 1e-5
INTERACTION.SIG.RES <- ALL.RES.MODEL3[
  which(ALL.RES.MODEL3$Interaction_P_VAL < 1e-5),
  ,
  drop = FALSE
]

INTERACTION.SIG.RES <- INTERACTION.SIG.RES[
  order(INTERACTION.SIG.RES$Interaction_P_VAL),
  ,
  drop = FALSE
]

################################################################################
# 10. Save Model 3 results separately
################################################################################

fwrite(
  ALL.RES.MODEL3,
  "Results/Model3/BAMBAM_Model3_All_Annotated_hg38.csv"
)

fwrite(
  INTERACTION.FDR.RES,
  "Results/Model3/BAMBAM_Model3_Interaction_FDR_Hits.csv"
)

fwrite(
  INTERACTION.SIG.RES,
  "Results/Model3/BAMBAM_Model3_Interaction_Suggestive_Hits.csv"
)

save(
  ALL.RES.MODEL3,
  INTERACTION.FDR.RES,
  INTERACTION.SIG.RES,
  pheno3,
  BMI_mean3,
  design3,
  file = "Results/Model3/BAMBAM_Model3_Interaction.RData"
)

################################################################################
# 11. View interaction results
################################################################################

print(c(
  Total_probes = nrow(ALL.RES.MODEL3),
  Successful_models = sum(ALL.RES.MODEL3$Status == "OK"),
  Failed_models = sum(ALL.RES.MODEL3$Status != "OK"),
  Interaction_FDR_hits = nrow(INTERACTION.FDR.RES),
  Interaction_suggestive_hits = nrow(INTERACTION.SIG.RES)
))

head(
  ALL.RES.MODEL3[
    order(ALL.RES.MODEL3$Interaction_P_VAL),
    c(
      "probeID", "UCSC_RefGene_Name",
      "Interaction_BETA", "Interaction_SE",
      "Interaction_P_VAL", "Interaction_FDR"
    )
  ],
  20
)



################################################################################
# 12. MODEL 3: QQ PLOT AND P-VALUE HISTOGRAM
# Reuse the exact plotting function from your previous analysis
################################################################################

stopifnot(
  exists("ALL.RES.MODEL3"),
  exists("plot_ewas"),
  is.function(plot_ewas),
  "Interaction_P_VAL" %in% names(ALL.RES.MODEL3)
)

# Match the input format expected by your existing function
all.results.Interaction <- data.frame(
  probeID = ALL.RES.MODEL3$probeID,
  P_VAL = ALL.RES.MODEL3$Interaction_P_VAL
)

# Same filtering, zero-p handling, ENmix QQ calculation,
# confidence band, histogram bins, colors, and output format
plot_ewas(
  results = all.results.Interaction,
  exposure = "Model3_BMIxTobacco_Interaction"
)

############################################################################




stopifnot(isTRUE(fit_followup3$converged))

# Extract coefficients
coef_followup3 <- coef(fit_followup3)

# Calculate HC0 covariance matrix
V_followup3 <- sandwich::vcovHC(
  fit_followup3,
  type = "HC0"
)

# Verify dimensions
stopifnot(
  is.matrix(V_followup3),
  nrow(V_followup3) == length(coef_followup3),
  ncol(V_followup3) == length(coef_followup3)
)

# Add missing coefficient labels
if (is.null(rownames(V_followup3))) {
  rownames(V_followup3) <- names(coef_followup3)
}

if (is.null(colnames(V_followup3))) {
  colnames(V_followup3) <- names(coef_followup3)
}

# Align covariance matrix with coefficient order
V_followup3 <- V_followup3[
  names(coef_followup3),
  names(coef_followup3),
  drop = FALSE
]

# Check results
stopifnot(
  all(is.finite(coef_followup3)),
  all(is.finite(V_followup3))
)

# Display estimates with the same HC0 SEs and asymptotic z tests
print(lmtest::coeftest(
  fit_followup3,
  vcov. = V_followup3,
  df = Inf
))




################################################################################
# CONTINUE AFTER coeftest(fit_followup3, vcov. = V_followup3, df = Inf)
# cg02681232_TC21 / MAP4K4
################################################################################

library(ggplot2)
library(data.table)

outdir_followup3 <- file.path(
  "Results", "Model3", "MAP4K4_Interaction"
)

dir.create(outdir_followup3, recursive = TRUE, showWarnings = FALSE)

interaction_term3 <- "BMI_c:TOBGROUP1"
critical3 <- qnorm(0.975)

# Labels assume 0 = no tobacco use and 1 = tobacco use
group_labels3 <- c(
  "0" = "No tobacco use",
  "1" = "Tobacco use"
)

################################################################################
# 1. Verify that the interaction matches the original EWAS result
################################################################################

original_row3 <- match(
  "cg02681232_TC21",
  ALL.RES.MODEL3$probeID
)

stopifnot(
  !is.na(original_row3),
  isTRUE(all.equal(
    unname(coef_followup3[interaction_term3]),
    ALL.RES.MODEL3$Interaction_BETA[original_row3],
    tolerance = 1e-6
  ))
)

################################################################################
# 2. Group-specific BMI slopes and 95% confidence intervals
# Same HC0 covariance and asymptotic z tests
################################################################################

L_followup3 <- matrix(
  0,
  nrow = 3,
  ncol = length(coef_followup3),
  dimnames = list(
    c(
      "BMI slope: no tobacco use",
      "BMI slope: tobacco use",
      "Interaction: group 1 minus group 0"
    ),
    names(coef_followup3)
  )
)

L_followup3[1, "BMI_c"] <- 1

L_followup3[2, "BMI_c"] <- 1
L_followup3[2, interaction_term3] <- 1

L_followup3[3, interaction_term3] <- 1

slope_est3 <- as.numeric(L_followup3 %*% coef_followup3)

slope_var3 <- diag(
  L_followup3 %*% V_followup3 %*% t(L_followup3)
)

stopifnot(all(is.finite(slope_var3)), all(slope_var3 > 0))

slope_se3 <- sqrt(slope_var3)

slopes_followup3 <- data.frame(
  Contrast = rownames(L_followup3),
  Estimate = slope_est3,
  SE = slope_se3,
  CI_lower = slope_est3 - critical3 * slope_se3,
  CI_upper = slope_est3 + critical3 * slope_se3,
  Z = slope_est3 / slope_se3,
  P_value = 2 * pnorm(
    abs(slope_est3 / slope_se3),
    lower.tail = FALSE
  ),
  row.names = NULL
)

print(slopes_followup3)

fwrite(
  slopes_followup3,
  file.path(outdir_followup3, "MAP4K4_Group_Slopes.csv")
)

################################################################################
# 3. Summarize BMI distributions and overlap
################################################################################

bmi_summary3 <- do.call(
  rbind,
  lapply(c("0", "1"), function(g) {
    
    x <- dat_followup3$PrepregBMI[
      dat_followup3$TOBGROUP == g
    ]
    
    stopifnot(length(x) > 1, all(is.finite(x)))
    
    data.frame(
      TOBGROUP = g,
      Group = unname(group_labels3[g]),
      N = length(x),
      BMI_min = min(x),
      BMI_Q1 = unname(quantile(x, 0.25)),
      BMI_median = median(x),
      BMI_mean = mean(x),
      BMI_Q3 = unname(quantile(x, 0.75)),
      BMI_max = max(x),
      BMI_SD = sd(x)
    )
  })
)

overlap_low3 <- max(bmi_summary3$BMI_min)
overlap_high3 <- min(bmi_summary3$BMI_max)
has_overlap3 <- overlap_low3 < overlap_high3

bmi_summary3$N_in_common_BMI_range <- vapply(
  bmi_summary3$TOBGROUP,
  function(g) {
    if (!has_overlap3) return(0L)
    
    sum(
      dat_followup3$TOBGROUP == g &
        dat_followup3$PrepregBMI >= overlap_low3 &
        dat_followup3$PrepregBMI <= overlap_high3
    )
  },
  integer(1)
)

print(bmi_summary3)

if (has_overlap3) {
  cat(
    "\nCommon observed BMI range:",
    round(overlap_low3, 2), "to",
    round(overlap_high3, 2), "\n"
  )
} else {
  warning("No overlapping BMI interval between tobacco groups.")
}

fwrite(
  bmi_summary3,
  file.path(outdir_followup3, "MAP4K4_BMI_By_Tobacco_Group.csv")
)

################################################################################
# 4. Calculate adjusted predictions and confidence intervals
#
# Both groups standardized to the same pooled covariates:
# mean maternal age and pooled Hollingshead distribution.
# Predictions restricted to each group's observed BMI range.
################################################################################

X_followup3 <- model.matrix(fit_followup3)
X_followup3 <- X_followup3[, names(coef_followup3), drop = FALSE]

X_average3 <- colMeans(X_followup3)

prediction_followup3 <- do.call(
  rbind,
  lapply(c("0", "1"), function(g) {
    
    observed_bmi <- dat_followup3$PrepregBMI[
      dat_followup3$TOBGROUP == g
    ]
    
    bmi_grid <- seq(
      min(observed_bmi),
      max(observed_bmi),
      length.out = 200
    )
    
    Xnew <- matrix(
      rep(X_average3, each = length(bmi_grid)),
      nrow = length(bmi_grid),
      dimnames = list(NULL, names(X_average3))
    )
    
    Xnew[, "(Intercept)"] <- 1
    Xnew[, "BMI_c"] <- bmi_grid - BMI_mean3
    Xnew[, "TOBGROUP1"] <- as.numeric(g)
    
    Xnew[, interaction_term3] <-
      (bmi_grid - BMI_mean3) * as.numeric(g)
    
    fitted_mean <- as.numeric(Xnew %*% coef_followup3)
    
    prediction_var <- rowSums(
      (Xnew %*% V_followup3) * Xnew
    )
    
    stopifnot(
      all(is.finite(prediction_var)),
      all(prediction_var >= -1e-10)
    )
    
    prediction_se <- sqrt(pmax(prediction_var, 0))
    
    data.frame(
      PrepregBMI = bmi_grid,
      TOBGROUP = g,
      Adjusted_Mvalue = fitted_mean,
      CI_lower = fitted_mean - critical3 * prediction_se,
      CI_upper = fitted_mean + critical3 * prediction_se
    )
  })
)

# Adjust individual points to the same pooled covariates
nuisance_terms3 <- c("MaternalAge", "Hollingshead1")

nuisance_deviation3 <- sweep(
  X_followup3[, nuisance_terms3, drop = FALSE],
  MARGIN = 2,
  STATS = X_average3[nuisance_terms3],
  FUN = "-"
)

dat_followup3$Adjusted_Mvalue <-
  dat_followup3$Mvalue -
  as.numeric(
    nuisance_deviation3 %*% coef_followup3[nuisance_terms3]
  )

dat_followup3$Group <- factor(
  as.character(dat_followup3$TOBGROUP),
  levels = c("0", "1"),
  labels = unname(group_labels3)
)

prediction_followup3$Group <- factor(
  prediction_followup3$TOBGROUP,
  levels = c("0", "1"),
  labels = unname(group_labels3)
)

################################################################################
# 5. Adjusted interaction plot
################################################################################

interaction_plot3 <- ggplot() +
  geom_ribbon(
    data = prediction_followup3,
    aes(
      x = PrepregBMI,
      ymin = CI_lower,
      ymax = CI_upper,
      fill = Group
    ),
    alpha = 0.18
  ) +
  geom_point(
    data = dat_followup3,
    aes(
      x = PrepregBMI,
      y = Adjusted_Mvalue,
      color = Group
    ),
    alpha = 0.65,
    size = 2
  ) +
  geom_line(
    data = prediction_followup3,
    aes(
      x = PrepregBMI,
      y = Adjusted_Mvalue,
      color = Group
    ),
    linewidth = 1
  ) +
  geom_rug(
    data = dat_followup3,
    aes(x = PrepregBMI, color = Group),
    sides = "b",
    alpha = 0.5
  ) +
  scale_color_manual(values = c("#2878A0", "#D55E00")) +
  scale_fill_manual(values = c("#2878A0", "#D55E00")) +
  labs(
    title = "BMI × tobacco interaction at cg02681232",
    subtitle = paste0(
      "MAP4K4 | Interaction P = ",
      format.pval(slopes_followup3$P_value[3], digits = 3)
    ),
    x = "Prepregnancy BMI (kg/m²)",
    y = "Covariate-adjusted methylation M-value",
    color = NULL,
    fill = NULL,
    caption = paste(
      "Adjusted for maternal age and Hollingshead using pooled covariates.",
      "Shading: pointwise 95% confidence intervals for fitted means.",
      "Lines restricted to each group's observed BMI range.",
      sep = "\n"
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.caption = element_text(hjust = 0)
  )

if (has_overlap3) {
  interaction_plot3 <- interaction_plot3 +
    geom_vline(
      xintercept = c(overlap_low3, overlap_high3),
      linetype = "dotted",
      color = "gray50"
    )
}

print(interaction_plot3)

ggsave(
  file.path(outdir_followup3, "MAP4K4_Adjusted_Interaction.png"),
  interaction_plot3,
  width = 8,
  height = 6,
  dpi = 300
)

################################################################################
# 6. Leave-one-out sensitivity analysis
# Includes covariance-matrix naming fix
# Original BMI centering is retained for every refit.
################################################################################

full_interaction_beta3 <- slopes_followup3$Estimate[3]
full_interaction_se3 <- slopes_followup3$SE[3]

loo_failure3 <- function(message) {
  data.frame(
    Interaction_BETA_LOO = NA_real_,
    Interaction_SE_LOO = NA_real_,
    CI_lower = NA_real_,
    CI_upper = NA_real_,
    Interaction_P_LOO = NA_real_,
    Status = message
  )
}

loo_one3 <- function(i) {
  
  tryCatch(
    {
      fit_i <- MASS::rlm(
        Mvalue ~ BMI_c * TOBGROUP + MaternalAge + Hollingshead,
        data = dat_followup3[-i, , drop = FALSE],
        maxit = 200,
        na.action = na.fail
      )
      
      if (!isTRUE(fit_i$converged)) {
        stop("Model did not converge")
      }
      
      coef_i <- coef(fit_i)
      V_i <- sandwich::vcovHC(fit_i, type = "HC0")
      
      stopifnot(
        is.matrix(V_i),
        nrow(V_i) == length(coef_i),
        ncol(V_i) == length(coef_i)
      )
      
      # FIX: label covariance matrix if names are missing
      if (is.null(rownames(V_i))) {
        rownames(V_i) <- names(coef_i)
      }
      
      if (is.null(colnames(V_i))) {
        colnames(V_i) <- names(coef_i)
      }
      
      V_i <- V_i[names(coef_i), names(coef_i), drop = FALSE]
      
      beta_i <- unname(coef_i[interaction_term3])
      se_i <- sqrt(V_i[interaction_term3, interaction_term3])
      
      if (!all(is.finite(c(beta_i, se_i))) || se_i <= 0) {
        stop("Invalid interaction estimate or SE")
      }
      
      data.frame(
        Interaction_BETA_LOO = beta_i,
        Interaction_SE_LOO = se_i,
        CI_lower = beta_i - critical3 * se_i,
        CI_upper = beta_i + critical3 * se_i,
        Interaction_P_LOO = 2 * pnorm(
          abs(beta_i / se_i),
          lower.tail = FALSE
        ),
        Status = "OK"
      )
    },
    error = function(e) {
      loo_failure3(paste("Error:", conditionMessage(e)))
    },
    warning = function(w) {
      loo_failure3(paste("Warning:", conditionMessage(w)))
    }
  )
}

loo_results3 <- do.call(
  rbind,
  lapply(seq_len(nrow(dat_followup3)), loo_one3)
)

influence_followup3 <- cbind(
  data.frame(
    Subject_removed = as.character(dat_followup3$Subject),
    TOBGROUP = as.character(dat_followup3$TOBGROUP),
    PrepregBMI = dat_followup3$PrepregBMI,
    Mvalue = dat_followup3$Mvalue,
    Robust_weight = as.numeric(fit_followup3$w)
  ),
  loo_results3
)

influence_followup3$Change_in_interaction <-
  influence_followup3$Interaction_BETA_LOO -
  full_interaction_beta3

# Descriptive sensitivity measure, not a formal DFBETAS statistic
influence_followup3$Abs_change_in_full_SE_units <-
  abs(influence_followup3$Change_in_interaction) /
  full_interaction_se3

influence_followup3$Sign_changed <-
  sign(influence_followup3$Interaction_BETA_LOO) !=
  sign(full_interaction_beta3)

influence_followup3 <- influence_followup3[
  order(
    influence_followup3$Abs_change_in_full_SE_units,
    decreasing = TRUE,
    na.last = TRUE
  ),
]

cat("\nTen participant omissions with the largest coefficient changes:\n")

print(head(
  influence_followup3[, c(
    "Subject_removed", "TOBGROUP", "PrepregBMI",
    "Robust_weight", "Interaction_BETA_LOO",
    "Interaction_P_LOO", "Abs_change_in_full_SE_units",
    "Sign_changed", "Status"
  )],
  10
))

cat("\nLeave-one-out model status:\n")
print(table(influence_followup3$Status))

ok_loo3 <- influence_followup3$Status == "OK"

if (any(ok_loo3)) {
  cat("\nRange of leave-one-out interaction coefficients:\n")
  print(range(influence_followup3$Interaction_BETA_LOO[ok_loo3]))
  
  cat("\nRange of leave-one-out unadjusted P-values:\n")
  print(range(influence_followup3$Interaction_P_LOO[ok_loo3]))
  
  cat(
    "\nNumber of coefficient sign changes:",
    sum(influence_followup3$Sign_changed[ok_loo3]),
    "\n"
  )
}

fwrite(
  influence_followup3,
  file.path(outdir_followup3, "MAP4K4_Leave_One_Out_Diagnostics.csv")
)

################################################################################
# 7. Plot the 15 most influential participant omissions
################################################################################

top_influence3 <- head(
  influence_followup3[ok_loo3, , drop = FALSE],
  15
)

if (nrow(top_influence3) > 0) {
  
  top_influence3$Subject_removed <- factor(
    top_influence3$Subject_removed,
    levels = rev(top_influence3$Subject_removed)
  )
  
  influence_plot3 <- ggplot(
    top_influence3,
    aes(
      x = Subject_removed,
      y = Interaction_BETA_LOO,
      ymin = CI_lower,
      ymax = CI_upper
    )
  ) +
    geom_hline(
      yintercept = full_interaction_beta3,
      color = "red3",
      linetype = "dashed"
    ) +
    geom_hline(
      yintercept = 0,
      color = "gray65",
      linetype = "dotted"
    ) +
    geom_pointrange(color = "#2878A0") +
    coord_flip() +
    labs(
      title = "MAP4K4 interaction: leave-one-out sensitivity",
      subtitle = "Largest changes after removing one participant",
      x = "Participant removed",
      y = "Interaction coefficient and 95% CI",
      caption = "Red dashed line: full-sample interaction estimate."
    ) +
    theme_classic(base_size = 12)
  
  print(influence_plot3)
  
  ggsave(
    file.path(outdir_followup3, "MAP4K4_Leave_One_Out.png"),
    influence_plot3,
    width = 8,
    height = 6,
    dpi = 300
  )
}

################################################################################
# 8. Save follow-up objects
################################################################################

save(
  fit_followup3,
  coef_followup3,
  V_followup3,
  slopes_followup3,
  bmi_summary3,
  prediction_followup3,
  dat_followup3,
  influence_followup3,
  interaction_plot3,
  BMI_mean3,
  file = file.path(outdir_followup3, "MAP4K4_Interaction_Followup.RData")
)











