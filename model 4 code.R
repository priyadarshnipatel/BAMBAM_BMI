################################################################################
# MODEL 4: BMI × TOBACCO INTERACTION, ADJUSTED FOR GWG
#
# Mvalue ~ BMI_c * TOBGROUP + MaternalAge + Hollingshead + AvgGainPerWk.Preg
#
# Same methods as Model 3:
#   MASS::rlm, maxit = 200
#   HC0 standard errors
#   Asymptotic z tests
#   BH and Bonferroni correction separately for each term
#
# GWG is included as a continuous covariate.
# Model 3 objects and results are preserved.
################################################################################

library(MASS)
library(sandwich)
library(lmtest)
library(data.table)
library(ggplot2)

################################################################################
# 1. Check existing objects and confirm ch probes were removed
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

if (!requireNamespace("ENmix", quietly = TRUE)) {
  stop("Install ENmix before running this script.")
}

cat("Confirmed: no ch probes remain.\n")

################################################################################
# 2. Prepare phenotype data, including GWG
################################################################################

base_vars4 <- c(
  "Subject", "PrepregBMI", "TOBGROUP",
  "MaternalAge", "Hollingshead"
)

stopifnot(all(base_vars4 %in% names(pheno_analysis)))

pheno4_source <- as.data.frame(pheno_analysis)

# If GWG is not already in pheno_analysis, recover it using participant IDs.
if (!"AvgGainPerWk.Preg" %in% names(pheno4_source)) {
  
  if (
    !exists("bmi_file") ||
    !all(c("Subject", "AvgGainPerWk.Preg") %in% names(bmi_file))
  ) {
    stop("AvgGainPerWk.Preg must be present in pheno_analysis or bmi_file.")
  }
  
  gwg_ids4 <- trimws(as.character(bmi_file$Subject))
  
  stopifnot(
    !anyNA(gwg_ids4),
    !anyDuplicated(gwg_ids4)
  )
  
  pheno4_source$AvgGainPerWk.Preg <- bmi_file$AvgGainPerWk.Preg[
    match(
      trimws(as.character(pheno4_source$Subject)),
      gwg_ids4
    )
  ]
}

pheno4_source <- pheno4_source[
  , c(base_vars4, "AvgGainPerWk.Preg"),
  drop = FALSE
]

stopifnot(
  is.numeric(pheno4_source$PrepregBMI),
  is.numeric(pheno4_source$MaternalAge),
  is.numeric(pheno4_source$AvgGainPerWk.Preg)
)

# Use complete cases for all Model 4 variables.
keep4 <- complete.cases(pheno4_source) &
  is.finite(pheno4_source$PrepregBMI) &
  is.finite(pheno4_source$MaternalAge) &
  is.finite(pheno4_source$AvgGainPerWk.Preg)

pheno4 <- pheno4_source[keep4, , drop = FALSE]

stopifnot(
  nrow(pheno4) > 0,
  all(as.character(pheno4$TOBGROUP) %in% c("0", "1")),
  all(as.character(pheno4$Hollingshead) %in% c("0", "1"))
)

pheno4$TOBGROUP <- factor(
  as.character(pheno4$TOBGROUP),
  levels = c("0", "1")
)

pheno4$Hollingshead <- factor(
  as.character(pheno4$Hollingshead),
  levels = c("0", "1")
)

contrasts(pheno4$TOBGROUP) <- contr.treatment(c("0", "1"))
contrasts(pheno4$Hollingshead) <- contr.treatment(c("0", "1"))

# Preserve the Model 3 BMI reference for comparability.
BMI_mean4 <- if (exists("BMI_mean3")) {
  BMI_mean3
} else {
  mean(pheno_analysis$PrepregBMI)
}

stopifnot(
  length(BMI_mean4) == 1L,
  is.finite(BMI_mean4)
)

pheno4$BMI_c <- pheno4$PrepregBMI - BMI_mean4

# Match participants without making another large methylation matrix.
sample_idx4 <- match(
  as.character(pheno4$Subject),
  colnames(M_mat)
)

stopifnot(
  !anyNA(sample_idx4),
  identical(
    colnames(M_mat)[sample_idx4],
    as.character(pheno4$Subject)
  )
)

cat("Participants before restriction:", nrow(pheno4_source), "\n")
cat("Model 4 participants:", nrow(pheno4), "\n")
cat("Excluded for missing/non-finite variables:", sum(!keep4), "\n")
cat("Probes:", nrow(M_mat), "\n")
cat("BMI centering reference:", BMI_mean4, "\n")

print(table(pheno4$TOBGROUP))
print(summary(pheno4$AvgGainPerWk.Preg))

sample_flow4 <- data.frame(
  Subject = as.character(pheno4_source$Subject),
  Included_Model4 = keep4,
  GWG_missing_or_nonfinite =
    !is.finite(pheno4_source$AvgGainPerWk.Preg)
)

dir.create(
  "Results/Model4",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  sample_flow4,
  "Results/Model4/BAMBAM_Model4_Sample_Flow.csv"
)

################################################################################
# 3. Check that the model is estimable
################################################################################

design4 <- model.matrix(
  ~ BMI_c * TOBGROUP + MaternalAge + Hollingshead + AvgGainPerWk.Preg,
  data = pheno4
)

stopifnot(
  qr(design4)$rank == ncol(design4),
  nrow(design4) > ncol(design4)
)

probe_followup4 <- "cg02681232_TC21"
stopifnot(probe_followup4 %in% rownames(M_mat))

################################################################################
# 4. Robust regression function
################################################################################

result_names4 <- c(
  "BMI_BETA", "BMI_SE", "BMI_P_VAL",
  "Tobacco_BETA", "Tobacco_SE", "Tobacco_P_VAL",
  "Interaction_BETA", "Interaction_SE", "Interaction_P_VAL"
)

RLMtest4 <- function(y, phenotype) {
  
  tryCatch(
    {
      if (any(!is.finite(y))) {
        stop("Missing or non-finite M-values")
      }
      
      dat <- phenotype
      dat$Mvalue <- as.numeric(y)
      
      mod <- MASS::rlm(
        Mvalue ~ BMI_c * TOBGROUP +
          MaternalAge + Hollingshead + AvgGainPerWk.Preg,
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
    
    # Same warning handling as Model 3.
    warning = function(w) {
      list(
        values = rep(NA_real_, 9),
        status = paste("Warning:", conditionMessage(w))
      )
    }
  )
}

################################################################################
# 5. Run Model 4 across all probes
################################################################################

n_probes4 <- nrow(M_mat)

results4 <- matrix(
  NA_real_,
  nrow = n_probes4,
  ncol = length(result_names4),
  dimnames = list(NULL, result_names4)
)

status4 <- character(n_probes4)

for (i4 in seq_len(n_probes4)) {
  
  fit4 <- RLMtest4(
    y = M_mat[i4, sample_idx4],
    phenotype = pheno4
  )
  
  results4[i4, ] <- fit4$values
  status4[i4] <- fit4$status
  
  if (i4 %% 10000L == 0L || i4 == n_probes4) {
    cat("Completed", i4, "of", n_probes4, "probes\n")
  }
}

ALL.RES.MODEL4 <- data.frame(
  probeID = rownames(M_mat),
  results4,
  Status = status4,
  stringsAsFactors = FALSE
)

rm(results4, status4, fit4)
gc()

################################################################################
# 6. Multiple-testing correction separately for each term
################################################################################

for (term4 in c("BMI", "Tobacco", "Interaction")) {
  
  p4 <- ALL.RES.MODEL4[[paste0(term4, "_P_VAL")]]
  
  ALL.RES.MODEL4[[paste0(term4, "_FDR")]] <- p.adjust(
    p4,
    method = "BH",
    n = n_probes4
  )
  
  ALL.RES.MODEL4[[paste0(term4, "_Bonferroni")]] <- p.adjust(
    p4,
    method = "bonferroni",
    n = n_probes4
  )
}

################################################################################
# 7. Save raw results before annotation
################################################################################

fwrite(
  ALL.RES.MODEL4,
  "Results/Model4/BAMBAM_Model4_All_Results.csv"
)

################################################################################
# 8. Add existing annotation using full probe IDs
################################################################################

stopifnot(
  "probeID" %in% names(annot),
  !anyDuplicated(annot$probeID)
)

idx4 <- match(ALL.RES.MODEL4$probeID, annot$probeID)

print(table(Annotation_matched = !is.na(idx4)))

if (all(is.na(idx4))) {
  stop("No annotation matches. Raw Model 4 results have been saved.")
}

matched_annot4 <- as.data.frame(annot)[
  idx4,
  setdiff(names(annot), "probeID"),
  drop = FALSE
]

rownames(matched_annot4) <- NULL

ALL.RES.MODEL4 <- cbind(ALL.RES.MODEL4, matched_annot4)

ALL.RES.MODEL4$Annotation_matched <- !is.na(idx4)
ALL.RES.MODEL4$Genome_build <- "hg38"
ALL.RES.MODEL4$CpG <- sub("_.*$", "", ALL.RES.MODEL4$probeID)

################################################################################
# 9. Extract interaction hits
################################################################################

INTERACTION.FDR.RES.MODEL4 <- ALL.RES.MODEL4[
  which(ALL.RES.MODEL4$Interaction_FDR < 0.05),
  ,
  drop = FALSE
]

INTERACTION.FDR.RES.MODEL4 <- INTERACTION.FDR.RES.MODEL4[
  order(INTERACTION.FDR.RES.MODEL4$Interaction_P_VAL),
  ,
  drop = FALSE
]

INTERACTION.SIG.RES.MODEL4 <- ALL.RES.MODEL4[
  which(ALL.RES.MODEL4$Interaction_P_VAL < 1e-5),
  ,
  drop = FALSE
]

INTERACTION.SIG.RES.MODEL4 <- INTERACTION.SIG.RES.MODEL4[
  order(INTERACTION.SIG.RES.MODEL4$Interaction_P_VAL),
  ,
  drop = FALSE
]

################################################################################
# 10. Save Model 4 results
################################################################################

fwrite(
  ALL.RES.MODEL4,
  "Results/Model4/BAMBAM_Model4_All_Annotated_hg38.csv"
)

fwrite(
  INTERACTION.FDR.RES.MODEL4,
  "Results/Model4/BAMBAM_Model4_Interaction_FDR_Hits.csv"
)

fwrite(
  INTERACTION.SIG.RES.MODEL4,
  "Results/Model4/BAMBAM_Model4_Interaction_Suggestive_Hits.csv"
)

save(
  ALL.RES.MODEL4,
  INTERACTION.FDR.RES.MODEL4,
  INTERACTION.SIG.RES.MODEL4,
  pheno4,
  BMI_mean4,
  design4,
  sample_idx4,
  sample_flow4,
  file = "Results/Model4/BAMBAM_Model4_Interaction.RData"
)

################################################################################
# 11. View interaction results
################################################################################

print(c(
  Total_probes = nrow(ALL.RES.MODEL4),
  Successful_models = sum(ALL.RES.MODEL4$Status == "OK"),
  Failed_models = sum(ALL.RES.MODEL4$Status != "OK"),
  Interaction_FDR_hits = nrow(INTERACTION.FDR.RES.MODEL4),
  Interaction_suggestive_hits = nrow(INTERACTION.SIG.RES.MODEL4)
))

print(head(
  ALL.RES.MODEL4[
    order(ALL.RES.MODEL4$Interaction_P_VAL),
    c(
      "probeID", "UCSC_RefGene_Name",
      "Interaction_BETA", "Interaction_SE",
      "Interaction_P_VAL", "Interaction_FDR"
    )
  ],
  20
))

################################################################################
# 12. Interaction QQ plot and p-value histogram
# Same ENmix settings and histogram bins as before
################################################################################

plot_ewas4 <- function(results, exposure) {
  
  figdir4 <- "Results/Model4/Figures"
  
  dir.create(
    figdir4,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  p <- results$P_VAL
  p <- p[is.finite(p) & p >= 0 & p <= 1]
  
  if (!length(p)) {
    warning("No valid p-values to plot for ", exposure)
    return(invisible(NULL))
  }
  
  # Protect against log10(0) in the QQ plot.
  p_qq <- pmax(p, .Machine$double.xmin)
  
  ENmix::p.qqplot(
    p_qq,
    outf = file.path(figdir4, paste0("qq.", exposure)),
    outfmt = "jpg",
    draw.conf = TRUE,
    conf.col = "lightgray",
    conf.alpha = 0.95,
    pch = 20,
    col = "black",
    reducesize = 0
  )
  
  jpeg(
    file.path(
      figdir4,
      paste0("pvalue_histogram.", exposure, ".jpg")
    ),
    width = 1800,
    height = 1500,
    res = 300
  )
  
  on.exit(dev.off(), add = TRUE)
  
  hist(
    p,
    breaks = seq(0, 1, by = 0.02),
    main = paste(exposure, "EWAS"),
    xlab = "Unadjusted p-value",
    ylab = "Number of CpGs",
    col = "steelblue",
    border = "white",
    xlim = c(0, 1)
  )
}

all.results.Interaction.MODEL4 <- data.frame(
  probeID = ALL.RES.MODEL4$probeID,
  P_VAL = ALL.RES.MODEL4$Interaction_P_VAL
)

plot_ewas4(
  all.results.Interaction.MODEL4,
  "Model4_BMIxTobacco_Interaction"
)

################################################################################
# 13. MAP4K4 follow-up with GWG adjustment
# Follow up the Model 3 hit regardless of its Model 4 significance.
################################################################################

dat_followup4 <- as.data.frame(pheno4)

dat_followup4$Mvalue <- as.numeric(
  M_mat[probe_followup4, sample_idx4]
)

stopifnot(all(is.finite(dat_followup4$Mvalue)))

fit_followup4 <- MASS::rlm(
  Mvalue ~ BMI_c * TOBGROUP +
    MaternalAge + Hollingshead + AvgGainPerWk.Preg,
  data = dat_followup4,
  maxit = 200,
  na.action = na.fail
)

stopifnot(isTRUE(fit_followup4$converged))

coef_followup4 <- coef(fit_followup4)

V_followup4 <- sandwich::vcovHC(
  fit_followup4,
  type = "HC0"
)

stopifnot(
  is.matrix(V_followup4),
  nrow(V_followup4) == length(coef_followup4),
  ncol(V_followup4) == length(coef_followup4)
)

# Fix missing dimnames returned by vcovHC().
if (is.null(rownames(V_followup4))) {
  rownames(V_followup4) <- names(coef_followup4)
}

if (is.null(colnames(V_followup4))) {
  colnames(V_followup4) <- names(coef_followup4)
}

V_followup4 <- V_followup4[
  names(coef_followup4),
  names(coef_followup4),
  drop = FALSE
]

stopifnot(
  all(is.finite(coef_followup4)),
  all(is.finite(V_followup4))
)

print(lmtest::coeftest(
  fit_followup4,
  vcov. = V_followup4,
  df = Inf
))

outdir_followup4 <- file.path(
  "Results", "Model4", "MAP4K4_Interaction"
)

dir.create(
  outdir_followup4,
  recursive = TRUE,
  showWarnings = FALSE
)

interaction_term4 <- "BMI_c:TOBGROUP1"
critical4 <- qnorm(0.975)

# These labels assume 0 = no tobacco use and 1 = tobacco use.
group_labels4 <- c(
  "0" = "No tobacco use",
  "1" = "Tobacco use"
)

# Confirm that this refit reproduces the Model 4 EWAS coefficient.
original_row4 <- match(
  probe_followup4,
  ALL.RES.MODEL4$probeID
)

stopifnot(
  !is.na(original_row4),
  isTRUE(all.equal(
    unname(coef_followup4[interaction_term4]),
    ALL.RES.MODEL4$Interaction_BETA[original_row4],
    tolerance = 1e-6
  ))
)

################################################################################
# 14. Group-specific BMI slopes and 95% confidence intervals
################################################################################

L_followup4 <- matrix(
  0,
  nrow = 3,
  ncol = length(coef_followup4),
  dimnames = list(
    c(
      "BMI slope: no tobacco use",
      "BMI slope: tobacco use",
      "Interaction: group 1 minus group 0"
    ),
    names(coef_followup4)
  )
)

L_followup4[1, "BMI_c"] <- 1

L_followup4[2, "BMI_c"] <- 1
L_followup4[2, interaction_term4] <- 1

L_followup4[3, interaction_term4] <- 1

slope_est4 <- as.numeric(
  L_followup4 %*% coef_followup4
)

slope_var4 <- diag(
  L_followup4 %*% V_followup4 %*% t(L_followup4)
)

stopifnot(
  all(is.finite(slope_var4)),
  all(slope_var4 > 0)
)

slope_se4 <- sqrt(slope_var4)

slopes_followup4 <- data.frame(
  Contrast = rownames(L_followup4),
  Estimate = slope_est4,
  SE = slope_se4,
  CI_lower = slope_est4 - critical4 * slope_se4,
  CI_upper = slope_est4 + critical4 * slope_se4,
  Z = slope_est4 / slope_se4,
  P_value = 2 * pnorm(
    abs(slope_est4 / slope_se4),
    lower.tail = FALSE
  ),
  row.names = NULL
)

print(slopes_followup4)

fwrite(
  slopes_followup4,
  file.path(outdir_followup4, "MAP4K4_Group_Slopes.csv")
)

################################################################################
# 15. BMI distributions and overlap by tobacco group
################################################################################

bmi_summary4 <- do.call(
  rbind,
  lapply(c("0", "1"), function(g) {
    
    x <- dat_followup4$PrepregBMI[
      dat_followup4$TOBGROUP == g
    ]
    
    stopifnot(
      length(x) > 1,
      all(is.finite(x))
    )
    
    data.frame(
      TOBGROUP = g,
      Group = unname(group_labels4[g]),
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

overlap_low4 <- max(bmi_summary4$BMI_min)
overlap_high4 <- min(bmi_summary4$BMI_max)
has_overlap4 <- overlap_low4 < overlap_high4

bmi_summary4$N_in_common_BMI_range <- vapply(
  bmi_summary4$TOBGROUP,
  function(g) {
    
    if (!has_overlap4) return(0L)
    
    sum(
      dat_followup4$TOBGROUP == g &
        dat_followup4$PrepregBMI >= overlap_low4 &
        dat_followup4$PrepregBMI <= overlap_high4
    )
  },
  integer(1)
)

print(bmi_summary4)

if (has_overlap4) {
  cat(
    "\nCommon observed BMI range:",
    round(overlap_low4, 2), "to",
    round(overlap_high4, 2), "\n"
  )
} else {
  warning("No overlapping BMI interval between tobacco groups.")
}

fwrite(
  bmi_summary4,
  file.path(outdir_followup4, "MAP4K4_BMI_By_Tobacco_Group.csv")
)

################################################################################
# 16. Adjusted predictions and confidence intervals
#
# Standardize both groups to the same pooled covariates:
# mean maternal age, mean GWG, and pooled Hollingshead distribution.
#
# Restrict predictions to each group's observed BMI range.
################################################################################

X_followup4 <- model.matrix(fit_followup4)

X_followup4 <- X_followup4[
  , names(coef_followup4),
  drop = FALSE
]

X_average4 <- colMeans(X_followup4)

prediction_followup4 <- do.call(
  rbind,
  lapply(c("0", "1"), function(g) {
    
    observed_bmi <- dat_followup4$PrepregBMI[
      dat_followup4$TOBGROUP == g
    ]
    
    bmi_grid <- seq(
      min(observed_bmi),
      max(observed_bmi),
      length.out = 200
    )
    
    Xnew <- matrix(
      rep(X_average4, each = length(bmi_grid)),
      nrow = length(bmi_grid),
      dimnames = list(NULL, names(X_average4))
    )
    
    Xnew[, "(Intercept)"] <- 1
    Xnew[, "BMI_c"] <- bmi_grid - BMI_mean4
    Xnew[, "TOBGROUP1"] <- as.numeric(g)
    
    Xnew[, interaction_term4] <-
      (bmi_grid - BMI_mean4) * as.numeric(g)
    
    fitted_mean <- as.numeric(
      Xnew %*% coef_followup4
    )
    
    prediction_var <- rowSums(
      (Xnew %*% V_followup4) * Xnew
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
      CI_lower = fitted_mean - critical4 * prediction_se,
      CI_upper = fitted_mean + critical4 * prediction_se
    )
  })
)

# Adjust individual points to the same pooled covariates.
nuisance_terms4 <- c(
  "MaternalAge",
  "Hollingshead1",
  "AvgGainPerWk.Preg"
)

nuisance_deviation4 <- sweep(
  X_followup4[, nuisance_terms4, drop = FALSE],
  MARGIN = 2,
  STATS = X_average4[nuisance_terms4],
  FUN = "-"
)

dat_followup4$Adjusted_Mvalue <-
  dat_followup4$Mvalue -
  as.numeric(
    nuisance_deviation4 %*% coef_followup4[nuisance_terms4]
  )

dat_followup4$Group <- factor(
  as.character(dat_followup4$TOBGROUP),
  levels = c("0", "1"),
  labels = unname(group_labels4)
)

prediction_followup4$Group <- factor(
  prediction_followup4$TOBGROUP,
  levels = c("0", "1"),
  labels = unname(group_labels4)
)

################################################################################
# 17. Adjusted interaction plot
################################################################################

interaction_plot4 <- ggplot() +
  geom_ribbon(
    data = prediction_followup4,
    aes(
      x = PrepregBMI,
      ymin = CI_lower,
      ymax = CI_upper,
      fill = Group
    ),
    alpha = 0.18
  ) +
  geom_point(
    data = dat_followup4,
    aes(
      x = PrepregBMI,
      y = Adjusted_Mvalue,
      color = Group
    ),
    alpha = 0.65,
    size = 2
  ) +
  geom_line(
    data = prediction_followup4,
    aes(
      x = PrepregBMI,
      y = Adjusted_Mvalue,
      color = Group
    ),
    linewidth = 1
  ) +
  geom_rug(
    data = dat_followup4,
    aes(x = PrepregBMI, color = Group),
    sides = "b",
    alpha = 0.5
  ) +
  scale_color_manual(values = c("#2878A0", "#D55E00")) +
  scale_fill_manual(values = c("#2878A0", "#D55E00")) +
  labs(
    title = "BMI × tobacco interaction at cg02681232 (GWG-adjusted)",
    subtitle = paste0(
      "MAP4K4 | Interaction P = ",
      format.pval(slopes_followup4$P_value[3], digits = 3)
    ),
    x = "Prepregnancy BMI (kg/m²)",
    y = "Covariate-adjusted methylation M-value",
    color = NULL,
    fill = NULL,
    caption = paste(
      "Adjusted for maternal age, Hollingshead, and GWG using pooled covariates.",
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

if (has_overlap4) {
  interaction_plot4 <- interaction_plot4 +
    geom_vline(
      xintercept = c(overlap_low4, overlap_high4),
      linetype = "dotted",
      color = "gray50"
    )
}

print(interaction_plot4)

ggsave(
  file.path(outdir_followup4, "MAP4K4_Adjusted_Interaction.png"),
  interaction_plot4,
  width = 8,
  height = 6,
  dpi = 300
)

################################################################################
# 18. Leave-one-out sensitivity analysis
# Retain the original BMI centering in every refit.
################################################################################

full_interaction_beta4 <- slopes_followup4$Estimate[3]
full_interaction_se4 <- slopes_followup4$SE[3]

loo_failure4 <- function(message) {
  data.frame(
    Interaction_BETA_LOO = NA_real_,
    Interaction_SE_LOO = NA_real_,
    CI_lower = NA_real_,
    CI_upper = NA_real_,
    Interaction_P_LOO = NA_real_,
    Status = message
  )
}

loo_one4 <- function(i) {
  
  tryCatch(
    {
      fit_i <- MASS::rlm(
        Mvalue ~ BMI_c * TOBGROUP +
          MaternalAge + Hollingshead + AvgGainPerWk.Preg,
        data = dat_followup4[-i, , drop = FALSE],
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
      
      if (is.null(rownames(V_i))) {
        rownames(V_i) <- names(coef_i)
      }
      
      if (is.null(colnames(V_i))) {
        colnames(V_i) <- names(coef_i)
      }
      
      V_i <- V_i[
        names(coef_i),
        names(coef_i),
        drop = FALSE
      ]
      
      beta_i <- unname(coef_i[interaction_term4])
      se_i <- sqrt(V_i[interaction_term4, interaction_term4])
      
      if (!all(is.finite(c(beta_i, se_i))) || se_i <= 0) {
        stop("Invalid interaction estimate or SE")
      }
      
      data.frame(
        Interaction_BETA_LOO = beta_i,
        Interaction_SE_LOO = se_i,
        CI_lower = beta_i - critical4 * se_i,
        CI_upper = beta_i + critical4 * se_i,
        Interaction_P_LOO = 2 * pnorm(
          abs(beta_i / se_i),
          lower.tail = FALSE
        ),
        Status = "OK"
      )
    },
    
    error = function(e) {
      loo_failure4(paste("Error:", conditionMessage(e)))
    },
    
    warning = function(w) {
      loo_failure4(paste("Warning:", conditionMessage(w)))
    }
  )
}

loo_results4 <- do.call(
  rbind,
  lapply(seq_len(nrow(dat_followup4)), loo_one4)
)

influence_followup4 <- cbind(
  data.frame(
    Subject_removed = as.character(dat_followup4$Subject),
    TOBGROUP = as.character(dat_followup4$TOBGROUP),
    PrepregBMI = dat_followup4$PrepregBMI,
    Mvalue = dat_followup4$Mvalue,
    Robust_weight = as.numeric(fit_followup4$w)
  ),
  loo_results4
)

influence_followup4$Change_in_interaction <-
  influence_followup4$Interaction_BETA_LOO -
  full_interaction_beta4

# Descriptive sensitivity measure; this is not formal DFBETAS.
influence_followup4$Abs_change_in_full_SE_units <-
  abs(influence_followup4$Change_in_interaction) /
  full_interaction_se4

influence_followup4$Sign_changed <-
  sign(influence_followup4$Interaction_BETA_LOO) !=
  sign(full_interaction_beta4)

influence_followup4 <- influence_followup4[
  order(
    influence_followup4$Abs_change_in_full_SE_units,
    decreasing = TRUE,
    na.last = TRUE
  ),
  ,
  drop = FALSE
]

cat("\nTen omissions with the largest coefficient changes:\n")

print(head(
  influence_followup4[, c(
    "Subject_removed", "TOBGROUP", "PrepregBMI",
    "Robust_weight", "Interaction_BETA_LOO",
    "Interaction_P_LOO", "Abs_change_in_full_SE_units",
    "Sign_changed", "Status"
  )],
  10
))

cat("\nLeave-one-out model status:\n")
print(table(influence_followup4$Status))

ok_loo4 <- influence_followup4$Status == "OK"

if (any(ok_loo4)) {
  
  cat("\nRange of leave-one-out interaction coefficients:\n")
  print(range(
    influence_followup4$Interaction_BETA_LOO[ok_loo4]
  ))
  
  cat("\nRange of leave-one-out unadjusted P-values:\n")
  print(range(
    influence_followup4$Interaction_P_LOO[ok_loo4]
  ))
  
  cat(
    "\nNumber of coefficient sign changes:",
    sum(influence_followup4$Sign_changed[ok_loo4]),
    "\n"
  )
}

fwrite(
  influence_followup4,
  file.path(
    outdir_followup4,
    "MAP4K4_Leave_One_Out_Diagnostics.csv"
  )
)

################################################################################
# 19. Plot the 15 most influential participant omissions
################################################################################

top_influence4 <- head(
  influence_followup4[ok_loo4, , drop = FALSE],
  15
)

if (nrow(top_influence4) > 0) {
  
  top_influence4$Subject_removed <- factor(
    top_influence4$Subject_removed,
    levels = rev(top_influence4$Subject_removed)
  )
  
  influence_plot4 <- ggplot(
    top_influence4,
    aes(
      x = Subject_removed,
      y = Interaction_BETA_LOO,
      ymin = CI_lower,
      ymax = CI_upper
    )
  ) +
    geom_hline(
      yintercept = full_interaction_beta4,
      color = "red4",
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
  
  print(influence_plot4)
  
  ggsave(
    file.path(outdir_followup4, "MAP4K4_Leave_One_Out.png"),
    influence_plot4,
    width = 8,
    height = 6,
    dpi = 300
  )
}

################################################################################
# 20. Save follow-up objects
################################################################################

save(
  fit_followup4,
  coef_followup4,
  V_followup4,
  slopes_followup4,
  bmi_summary4,
  prediction_followup4,
  dat_followup4,
  influence_followup4,
  interaction_plot4,
  BMI_mean4,
  file = file.path(
    outdir_followup4,
    "MAP4K4_Interaction_Followup.RData"
  )
)

################################################################################
# 21. Compare models with and without GWG on identical participants
# This comparison is for cg02681232_TC21 only.
################################################################################

fit_noGWG_same4 <- MASS::rlm(
  Mvalue ~ BMI_c * TOBGROUP + MaternalAge + Hollingshead,
  data = dat_followup4,
  maxit = 200,
  na.action = na.fail
)

stopifnot(isTRUE(fit_noGWG_same4$converged))

extract_comparison4 <- function(fit, label) {
  
  cf <- lmtest::coeftest(
    fit,
    vcov. = sandwich::vcovHC(fit, type = "HC0"),
    df = Inf
  )
  
  b <- cf["BMI_c:TOBGROUP1", "Estimate"]
  se <- cf["BMI_c:TOBGROUP1", "Std. Error"]
  
  data.frame(
    Model = label,
    N = nrow(dat_followup4),
    Interaction_BETA = b,
    Interaction_SE = se,
    CI_lower = b - qnorm(0.975) * se,
    CI_upper = b + qnorm(0.975) * se,
    Interaction_P_VAL = cf[
      "BMI_c:TOBGROUP1",
      "Pr(>|z|)"
    ]
  )
}

comparison_same_sample4 <- rbind(
  extract_comparison4(
    fit_noGWG_same4,
    "Without GWG: Model 4 participants"
  ),
  extract_comparison4(
    fit_followup4,
    "With GWG: Model 4 participants"
  )
)

print(comparison_same_sample4)

fwrite(
  comparison_same_sample4,
  file.path(
    outdir_followup4,
    "MAP4K4_Same_Sample_GWG_Comparison.csv"
  )
)

# Follow-up slope and sensitivity P-values are unadjusted.
# Use ALL.RES.MODEL4$Interaction_FDR for EWAS significance.
# Follow-up confidence intervals do not account for CpG selection.
################################################################################

