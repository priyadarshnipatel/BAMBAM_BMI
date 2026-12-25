################################################################################
# MODEL 2: BMI + tobacco + maternal age + Hollingshead + GWG
# Outcome: placental DNAm M-values
#
# Existing objects needed:
# pheno: includes Subject and AvgGainPerWk.Preg
# M_mat: CpGs in rows, participant IDs in columns

library(MASS)
library(sandwich)
library(lmtest)
library(parallel)
library(data.table)

out_dir_m2 <- "Results/Model2_GWG"
dir.create(out_dir_m2, recursive = TRUE, showWarnings = FALSE)

################################################################################
# 1. Prepare complete cases for Model 2

vars_m2 <- c(
  "PrepregBMI", "TOBGROUP", "MaternalAge",
  "Hollingshead", "AvgGainPerWk.Preg"
)

stopifnot(
  all(c("Subject", vars_m2) %in% names(pheno)),
  is.matrix(M_mat),
  is.numeric(M_mat)
)

pheno_m2 <- as.data.frame(pheno)
pheno_m2$Subject <- trimws(as.character(pheno_m2$Subject))

# Verify continuous variables are numeric
continuous_m2 <- c("PrepregBMI", "MaternalAge", "AvgGainPerWk.Preg")

stopifnot(
  all(vapply(pheno_m2[, continuous_m2, drop = FALSE],
             is.numeric, logical(1))),
  !anyDuplicated(pheno_m2$Subject),
  !anyDuplicated(colnames(M_mat)),
  !is.null(rownames(M_mat)),
  !anyDuplicated(rownames(M_mat))
)

# Verify binary coding before converting to factors
for (v in c("TOBGROUP", "Hollingshead")) {
  observed <- as.character(pheno_m2[[v]])
  stopifnot(all(is.na(observed) | observed %in% c("0", "1")))
  pheno_m2[[v]] <- factor(observed, levels = c("0", "1"))
}

has_methylation_m2 <- !is.na(pheno_m2$Subject) &
  pheno_m2$Subject %in% colnames(M_mat)

complete_m2 <- complete.cases(pheno_m2[, vars_m2])

finite_m2 <- Reduce(
  `&`,
  lapply(pheno_m2[, continuous_m2, drop = FALSE], is.finite)
)

keep_m2 <- has_methylation_m2 & complete_m2 & finite_m2

print(c(
  Available_in_M_mat = sum(has_methylation_m2),
  Retained_Model2 = sum(keep_m2),
  Excluded_for_model_variables =
    sum(has_methylation_m2 & !(complete_m2 & finite_m2))
))

pheno_m2 <- pheno_m2[keep_m2, , drop = FALSE]
rownames(pheno_m2) <- pheno_m2$Subject

stopifnot(nrow(pheno_m2) > 0)

table(pheno_m2$TOBGROUP, useNA = "ifany")
summary(pheno_m2$AvgGainPerWk.Preg)

################################################################################
# 2. Align existing M-values to Model 2 participants
# Rows = participants; columns = CpGs

mvalue_matrix_m2 <- t(
  M_mat[, pheno_m2$Subject, drop = FALSE]
)

stopifnot(
  identical(rownames(mvalue_matrix_m2), pheno_m2$Subject),
  all(is.finite(mvalue_matrix_m2))
)

dim(mvalue_matrix_m2)

# Check design matrix
design_m2 <- model.matrix(
  ~ PrepregBMI + TOBGROUP + MaternalAge +
    Hollingshead + AvgGainPerWk.Preg,
  data = pheno_m2
)

stopifnot(
  qr(design_m2)$rank == ncol(design_m2),
  nrow(design_m2) > ncol(design_m2)
)

colnames(design_m2)

################################################################################
# 3. Test one CpG

test_data_m2 <- pheno_m2
test_data_m2$Mvalue <- as.numeric(mvalue_matrix_m2[, 1])

fit_test_m2 <- MASS::rlm(
  Mvalue ~ PrepregBMI + TOBGROUP + MaternalAge +
    Hollingshead + AvgGainPerWk.Preg,
  data = test_data_m2,
  maxit = 200
)

stopifnot(isTRUE(fit_test_m2$converged))

test_results_m2 <- lmtest::coeftest(
  fit_test_m2,
  vcov. = sandwich::vcovHC(fit_test_m2, type = "HC0"),
  df = Inf
)

colnames(mvalue_matrix_m2)[1]
test_results_m2

################################################################################
# 4. EWAS function following your lab's approach
# BMI and tobacco estimates are extracted from the same model.
# As in your lab's code, warnings/errors return NA results.

RLMtest_m2 <- function(
    meth_matrix, methcol, exposure, X1, X2, X3, X4) {
  
  tryCatch(
    {
      mod <- MASS::rlm(
        meth_matrix[, methcol] ~ exposure + X1 + X2 + X3 + X4,
        maxit = 200
      )
      
      if (!isTRUE(mod$converged)) {
        stop("Model did not converge")
      }
      
      cf <- lmtest::coeftest(
        mod,
        vcov. = sandwich::vcovHC(mod, type = "HC0"),
        df = Inf
      )
      
      # exposure = BMI; X11 = tobacco group 1 versus 0
      estimates <- cf[
        c("exposure", "X11"),
        c("Estimate", "Std. Error", "Pr(>|z|)"),
        drop = FALSE
      ]
      
      if (any(!is.finite(estimates))) {
        stop("Non-finite model results")
      }
      
      c(
        BMI_BETA = estimates[1, 1],
        BMI_SE = estimates[1, 2],
        BMI_P_VAL = estimates[1, 3],
        Tobacco_BETA = estimates[2, 1],
        Tobacco_SE = estimates[2, 2],
        Tobacco_P_VAL = estimates[2, 3]
      )
    },
    
    error = function(e) {
      message("Error at CpG ", methcol, ": ", conditionMessage(e))
      rep(NA_real_, 6)
    },
    
    warning = function(w) {
      message("Warning at CpG ", methcol, ": ", conditionMessage(w))
      rep(NA_real_, 6)
    }
  )
}

################################################################################
# 5. Run Model 2 EWAS
# mc.cores = 1 for Windows

ind.res_m2 <- parallel::mclapply(
  setNames(
    seq_len(ncol(mvalue_matrix_m2)),
    colnames(mvalue_matrix_m2)
  ),
  RLMtest_m2,
  meth_matrix = mvalue_matrix_m2,
  exposure = pheno_m2$PrepregBMI,
  X1 = pheno_m2$TOBGROUP,
  X2 = pheno_m2$MaternalAge,
  X3 = pheno_m2$Hollingshead,
  X4 = pheno_m2$AvgGainPerWk.Preg,
  mc.cores = 1
)

# Save raw results immediately
saveRDS(
  ind.res_m2,
  file.path(out_dir_m2, "BAMBAM_Model2_raw_results.rds")
)

################################################################################
# 6. Process results

all.results.m2 <- as.data.table(do.call(rbind, ind.res_m2))

setnames(
  all.results.m2,
  c(
    "BMI_BETA", "BMI_SE", "BMI_P_VAL",
    "Tobacco_BETA", "Tobacco_SE", "Tobacco_P_VAL"
  )
)

all.results.m2[, probeID := names(ind.res_m2)]

setcolorder(
  all.results.m2,
  c(
    "probeID",
    "BMI_BETA", "BMI_SE", "BMI_P_VAL",
    "Tobacco_BETA", "Tobacco_SE", "Tobacco_P_VAL"
  )
)

all.results.BMI.m2 <- all.results.m2[, .(
  probeID,
  BETA = BMI_BETA,
  SE = BMI_SE,
  P_VAL = BMI_P_VAL
)]

all.results.Tobacco.m2 <- all.results.m2[, .(
  probeID,
  BETA = Tobacco_BETA,
  SE = Tobacco_SE,
  P_VAL = Tobacco_P_VAL
)]

# Correct separately for each exposure
all.results.BMI.m2[, FDR := p.adjust(P_VAL, method = "fdr")]
all.results.BMI.m2[, Bonferroni := p.adjust(P_VAL, method = "bonferroni")]

all.results.Tobacco.m2[, FDR := p.adjust(P_VAL, method = "fdr")]
all.results.Tobacco.m2[, Bonferroni := p.adjust(P_VAL, method = "bonferroni")]

# Check results
table(all.results.BMI.m2$FDR < 0.05, useNA = "always")
table(all.results.Tobacco.m2$FDR < 0.05, useNA = "always")

head(all.results.BMI.m2[order(P_VAL)])
head(all.results.Tobacco.m2[order(P_VAL)])

c(
  BMI_failed = sum(is.na(all.results.BMI.m2$P_VAL)),
  Tobacco_failed = sum(is.na(all.results.Tobacco.m2$P_VAL))
)

################################################################################
# 7. Save Model 2 results and participant information

fwrite(
  all.results.BMI.m2,
  file.path(out_dir_m2, "BAMBAM_Model2_BMI_GWGadjusted.csv")
)

fwrite(
  all.results.Tobacco.m2,
  file.path(out_dir_m2, "BAMBAM_Model2_Tobacco_GWGadjusted.csv")
)

fwrite(
  pheno_m2,
  file.path(out_dir_m2, "BAMBAM_Model2_Phenotype.csv")
)

save(
  all.results.m2, all.results.BMI.m2, all.results.Tobacco.m2,
  pheno_m2, design_m2,
  file = file.path(out_dir_m2, "BAMBAM_Model2_EWAS.RData")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir_m2, "BAMBAM_Model2_sessionInfo.txt")
)

################################################################################
# 8. QQ plots and p-value histograms

library(ENmix)

fig_dir_m2 <- file.path(out_dir_m2, "Figures")
dir.create(fig_dir_m2, recursive = TRUE, showWarnings = FALSE)

plot_ewas_m2 <- function(results, exposure) {
  
  p <- results$P_VAL
  p <- p[is.finite(p) & p >= 0 & p <= 1]
  
  if (length(p) == 0) {
    warning("No valid p-values for ", exposure)
    return(invisible(NULL))
  }
  
  ENmix::p.qqplot(
    pmax(p, .Machine$double.xmin),
    outf = file.path(fig_dir_m2, paste0("qq.Model2.", exposure)),
    outfmt = "jpg",
    draw.conf = TRUE,
    conf.col = "lightgray",
    conf.alpha = .95,
    pch = 20,
    col = "black",
    reducesize = 0
  )
  
  jpeg(
    file.path(fig_dir_m2, paste0("hist.Model2.", exposure, ".jpg")),
    width = 1800,
    height = 1500,
    res = 300
  )
  
  hist(
    p,
    breaks = seq(0, 1, by = 0.02),
    main = paste("Model 2:", exposure, "(GWG adjusted)"),
    xlab = "Unadjusted p-value",
    ylab = "Number of probes",
    col = "steelblue",
    border = "white",
    xlim = c(0, 1)
  )
  
  dev.off()
}

plot_ewas_m2(all.results.BMI.m2, "BMI")
plot_ewas_m2(all.results.Tobacco.m2, "Tobacco")

################################################################################
# 9. Annotate Model 2 using your existing EPIC v2 annotation object: anno

annotation_cols_m2 <- c(
  "probeID", "chr", "pos", "strand",
  "UCSC_RefGene_Name", "UCSC_RefGene_Group",
  "Relation_to_Island"
)

stopifnot(
  all(annotation_cols_m2 %in% names(anno)),
  !anyDuplicated(anno$probeID)
)

annot_m2 <- as.data.frame(anno)[, annotation_cols_m2, drop = FALSE]

ALL.RES.m2 <- as.data.frame(all.results.m2)

# Add adjusted p-values by matching IDs
bmi_idx_m2 <- match(ALL.RES.m2$probeID, all.results.BMI.m2$probeID)
tob_idx_m2 <- match(ALL.RES.m2$probeID, all.results.Tobacco.m2$probeID)

ALL.RES.m2$BMI_FDR <- all.results.BMI.m2$FDR[bmi_idx_m2]
ALL.RES.m2$BMI_Bonferroni <- all.results.BMI.m2$Bonferroni[bmi_idx_m2]

ALL.RES.m2$Tobacco_FDR <- all.results.Tobacco.m2$FDR[tob_idx_m2]
ALL.RES.m2$Tobacco_Bonferroni <-
  all.results.Tobacco.m2$Bonferroni[tob_idx_m2]

anno_idx_m2 <- match(ALL.RES.m2$probeID, annot_m2$probeID)

table(Annotation_matched = !is.na(anno_idx_m2))

if (all(is.na(anno_idx_m2))) {
  stop("No Model 2 probe IDs matched the annotation.")
}

matched_annot_m2 <- annot_m2[
  anno_idx_m2,
  setdiff(names(annot_m2), "probeID"),
  drop = FALSE
]

rownames(matched_annot_m2) <- NULL

ALL.RES.m2 <- cbind(ALL.RES.m2, matched_annot_m2)
ALL.RES.m2$Annotation_matched <- !is.na(anno_idx_m2)
ALL.RES.m2$Genome_build <- "hg38"
ALL.RES.m2$CpG <- sub("_.*$", "", ALL.RES.m2$probeID)

################################################################################
# 10. Extract annotated hits

FDR.RES.m2 <- ALL.RES.m2[
  which(ALL.RES.m2$BMI_FDR < 0.05 |
          ALL.RES.m2$Tobacco_FDR < 0.05),
  ,
  drop = FALSE
]

SIG.RES.m2 <- ALL.RES.m2[
  which(ALL.RES.m2$BMI_P_VAL < 1e-5 |
          ALL.RES.m2$Tobacco_P_VAL < 1e-5),
  ,
  drop = FALSE
]

BMI.FDR.RES.m2 <- ALL.RES.m2[
  which(ALL.RES.m2$BMI_FDR < 0.05), , drop = FALSE
]

Tobacco.FDR.RES.m2 <- ALL.RES.m2[
  which(ALL.RES.m2$Tobacco_FDR < 0.05), , drop = FALSE
]

c(
  Participants = nrow(pheno_m2),
  Tested_probes = nrow(ALL.RES.m2),
  BMI_FDR_hits = nrow(BMI.FDR.RES.m2),
  Tobacco_FDR_hits = nrow(Tobacco.FDR.RES.m2)
)

################################################################################
# 11. Save annotated Model 2 results

anno_dir_m2 <- file.path(out_dir_m2, "Annotation")
dir.create(anno_dir_m2, recursive = TRUE, showWarnings = FALSE)

fwrite(
  ALL.RES.m2,
  file.path(anno_dir_m2, "BAMBAM_Model2_All_Annotated_hg38.csv")
)

fwrite(
  FDR.RES.m2,
  file.path(anno_dir_m2, "BAMBAM_Model2_FDR_Hits_hg38.csv")
)

fwrite(
  SIG.RES.m2,
  file.path(anno_dir_m2, "BAMBAM_Model2_Suggestive_Hits_hg38.csv")
)

fwrite(
  BMI.FDR.RES.m2,
  file.path(anno_dir_m2, "BAMBAM_Model2_BMI_FDR_Hits_hg38.csv")
)

fwrite(
  Tobacco.FDR.RES.m2,
  file.path(anno_dir_m2, "BAMBAM_Model2_Tobacco_FDR_Hits_hg38.csv")
)

save(
  ALL.RES.m2, FDR.RES.m2, SIG.RES.m2,
  BMI.FDR.RES.m2, Tobacco.FDR.RES.m2,
  file = file.path(anno_dir_m2, "BAMBAM_Model2_Annotated_EWAS.RData")
)











# Check number of tobacco FDR hits
sum(ALL.RES.MODEL2$Tobacco_FDR < 0.05, na.rm = TRUE)

# Extract tobacco FDR hits
Tobacco.FDR.MODEL2 <- ALL.RES.MODEL2[
  which(ALL.RES.MODEL2$Tobacco_FDR < 0.05),
  ,
  drop = FALSE
]

# Sort by tobacco p-value
Tobacco.FDR.MODEL2 <- Tobacco.FDR.MODEL2[
  order(Tobacco.FDR.MODEL2$Tobacco_P_VAL),
  ,
  drop = FALSE
]

# View results
View(Tobacco.FDR.MODEL2)

# Print key columns
print(
  Tobacco.FDR.MODEL2[, intersect(
    c(
      "probeID", "UCSC_RefGene_Name",
      "Tobacco_BETA", "Tobacco_SE",
      "Tobacco_P_VAL", "Tobacco_FDR"
    ),
    names(Tobacco.FDR.MODEL2)
  ), drop = FALSE]
)















