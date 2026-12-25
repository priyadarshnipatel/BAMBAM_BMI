################################################################################
# UPDATED MODEL 1: FIVE CELL PCs, WITHOUT CIGGROUP
#
# Required existing objects:
# pheno, pheno_analysis, M_mat, tobacco_file, infant_sex, GAAs, annot
#
# CIGGROUP remains available in pheno but is NOT:
#   - included in the model
#   - required for complete-case selection
#
# No GWG or interaction term
################################################################################

library(MASS)
library(sandwich)
library(lmtest)
library(data.table)

################################################################################
# 1. Check objects and participant IDs
################################################################################

required_objects <- c(
  "pheno", "pheno_analysis", "M_mat",
  "tobacco_file", "infant_sex", "GAAs", "annot"
)

missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), envir = .GlobalEnv)
]

if (length(missing_objects) > 0) {
  stop("Missing objects: ", paste(missing_objects, collapse = ", "))
}

clean_id <- function(x) trimws(as.character(x))

check_ids <- function(x, label) {
  if (anyNA(x) || any(x == "") || anyDuplicated(x)) {
    stop(label, " has missing, blank, or duplicate IDs.")
  }
}

stopifnot(
  all(c(
    "Subject", "PrepregBMI", "TOBGROUP",
    "MaternalAge", "Hollingshead"
  ) %in% names(pheno)),
  all(c("Subject", "CIGGROUP", "MJGROUP") %in% names(tobacco_file)),
  all(c("Subject", "InfantSex") %in% names(infant_sex)),
  "Subject" %in% names(pheno_analysis),
  "Sample_Name" %in% names(GAAs),
  is.matrix(M_mat),
  is.numeric(M_mat),
  nrow(M_mat) > 0,
  !is.null(rownames(M_mat)),
  !is.null(colnames(M_mat)),
  !anyDuplicated(rownames(M_mat))
)

pheno_ids_new <- clean_id(pheno$Subject)
tobacco_ids_new <- clean_id(tobacco_file$Subject)
sex_ids_new <- clean_id(infant_sex$Subject)
gaa_ids_new <- clean_id(GAAs$Sample_Name)
model1_ids_new <- clean_id(pheno_analysis$Subject)
meth_ids_new <- clean_id(colnames(M_mat))

check_ids(pheno_ids_new, "pheno")
check_ids(tobacco_ids_new, "tobacco_file")
check_ids(sex_ids_new, "infant_sex")
check_ids(gaa_ids_new, "GAAs$Sample_Name")
check_ids(model1_ids_new, "pheno_analysis")
check_ids(meth_ids_new, "M_mat")

stopifnot(
  all(model1_ids_new %in% pheno_ids_new),
  all(model1_ids_new %in% meth_ids_new)
)

# Your previous code already removed ch probes
if (any(grepl("^ch", rownames(M_mat), ignore.case = TRUE))) {
  stop("ch probes remain in M_mat. Run your existing ch-filter block first.")
}

################################################################################
# 2. Update main pheno, then rebuild from original Model 1 participants
################################################################################

tobacco_match_new <- match(pheno_ids_new, tobacco_ids_new)
sex_match_new <- match(pheno_ids_new, sex_ids_new)

pheno$CIGGROUP <- tobacco_file$CIGGROUP[tobacco_match_new]
pheno$MJGROUP <- tobacco_file$MJGROUP[tobacco_match_new]
pheno$InfantSex <- infant_sex$InfantSex[sex_match_new]

# Rebuild from pheno, NOT from the previously filtered pheno_cell
pheno_cell <- as.data.frame(pheno)[
  match(model1_ids_new, pheno_ids_new),
  ,
  drop = FALSE
]

pheno_cell$Subject <- model1_ids_new
rownames(pheno_cell) <- NULL

# Remove any old cell-PC columns before recalculating PCA
old_pc_cols <- grep("^CellPC[0-9]+$", names(pheno_cell), value = TRUE)
if (length(old_pc_cols) > 0) {
  pheno_cell[old_pc_cols] <- NULL
}

################################################################################
# 3. Restrict and align GAAs to original Model 1 participants
################################################################################

cell_cols <- c(
  "Trophoblasts",
  "Stromal",
  "Hofbauer",
  "Endothelial",
  "nRBC",
  "Syncytiotrophoblast"
)

stopifnot(all(cell_cols %in% names(GAAs)))

gaa_match_new <- match(pheno_cell$Subject, gaa_ids_new)

cat("Original Model 1 participants:", nrow(pheno_cell), "\n")
cat("Matched to GAAs:", sum(!is.na(gaa_match_new)), "\n")
cat("Unmatched to GAAs:", sum(is.na(gaa_match_new)), "\n")

if (anyNA(gaa_match_new)) {
  print(pheno_cell$Subject[is.na(gaa_match_new)])
  stop("Resolve the unmatched GAAs IDs before proceeding.")
}

GAAs_model1 <- as.data.frame(GAAs)[
  gaa_match_new,
  ,
  drop = FALSE
]

stopifnot(
  identical(
    clean_id(GAAs_model1$Sample_Name),
    pheno_cell$Subject
  ),
  all(vapply(GAAs_model1[cell_cols], is.numeric, logical(1)))
)

cells_model1 <- as.matrix(
  GAAs_model1[, cell_cols, drop = FALSE]
)

rownames(cells_model1) <- pheno_cell$Subject

################################################################################
# 4. Code variables and select complete cases WITHOUT requiring CIGGROUP
################################################################################

binary_vars <- c("TOBGROUP", "MJGROUP", "Hollingshead")

for (v in binary_vars) {
  
  values <- trimws(as.character(pheno_cell[[v]]))
  values[values == ""] <- NA_character_
  
  if (!all(na.omit(values) %in% c("0", "1"))) {
    stop(v, " contains values other than 0/1. Check coding.")
  }
  
  pheno_cell[[v]] <- factor(values, levels = c("0", "1"))
}

# Preserve recorded infant-sex labels
sex_values <- trimws(as.character(pheno_cell$InfantSex))
sex_values[sex_values == ""] <- NA_character_

# If your data use special missing codes, enter them here.
# Do not include valid sex labels.
sex_missing_codes <- character(0)
sex_values[sex_values %in% sex_missing_codes] <- NA_character_

pheno_cell$InfantSex <- factor(sex_values)

cat("\nInfantSex coding before exclusions:\n")
print(table(pheno_cell$InfantSex, useNA = "ifany"))

stopifnot(
  is.numeric(pheno_cell$PrepregBMI),
  is.numeric(pheno_cell$MaternalAge)
)

required_vars <- c(
  "PrepregBMI", "TOBGROUP", "MaternalAge",
  "Hollingshead", "MJGROUP", "InfantSex"
)

cat("\nMissing values in required variables:\n")
print(colSums(is.na(pheno_cell[, required_vars, drop = FALSE])))

valid_pheno <- complete.cases(
  pheno_cell[, required_vars, drop = FALSE]
) &
  is.finite(pheno_cell$PrepregBMI) &
  is.finite(pheno_cell$MaternalAge)

valid_cells <- apply(
  cells_model1,
  1,
  function(x) all(is.finite(x))
)

sample_audit_cell <- data.frame(
  Subject = pheno_cell$Subject,
  Complete_phenotype = valid_pheno,
  Complete_cell_estimates = valid_cells,
  Included = valid_pheno & valid_cells
)

keep_cell <- sample_audit_cell$Included

pheno_cell <- droplevels(
  pheno_cell[keep_cell, , drop = FALSE]
)

GAAs_cell <- GAAs_model1[keep_cell, , drop = FALSE]
cells_for_pca <- cells_model1[keep_cell, , drop = FALSE]

cat("\nParticipants retained:", nrow(pheno_cell), "\n")
cat("Participants excluded:", sum(!keep_cell), "\n")

stopifnot(
  nrow(pheno_cell) > 5,
  identical(rownames(cells_for_pca), pheno_cell$Subject)
)

for (v in c(binary_vars, "InfantSex")) {
  
  cat("\n", v, ":\n", sep = "")
  print(table(pheno_cell[[v]], useNA = "ifany"))
  
  if (nlevels(pheno_cell[[v]]) < 2) {
    stop(v, " has fewer than two observed levels.")
  }
}

for (v in binary_vars) {
  contrasts(pheno_cell[[v]]) <- contr.treatment(c("0", "1"))
}

contrasts(pheno_cell$InfantSex) <-
  contr.treatment(levels(pheno_cell$InfantSex))

cat(
  "\nInfantSex reference level:",
  levels(pheno_cell$InfantSex)[1],
  "\n"
)

################################################################################
# 5. Correct tiny negative cell estimates and recalculate PCA
################################################################################

tol <- 1e-8

if (any(cells_for_pca < -tol)) {
  stop("Substantial negative cell estimates detected.")
}

tiny_negative <- cells_for_pca < 0 & cells_for_pca >= -tol

cat("Tiny negative values set to zero:", sum(tiny_negative), "\n")
cells_for_pca[tiny_negative] <- 0

print(summary(rowSums(cells_for_pca)))

# PCA uses ONLY the six cell-type estimates
# No rescaling to unit variance and no row-sum normalization
cell_pca <- prcomp(
  cells_for_pca,
  center = TRUE,
  scale. = FALSE
)

cell_eigenvalues <- cell_pca$sdev^2

if (sum(cell_eigenvalues) <= 0) {
  stop("No variation in cell composition.")
}

cell_variance <- cell_eigenvalues / sum(cell_eigenvalues)

CELL.PCA.VARIANCE <- data.frame(
  PC = paste0("CellPC", seq_along(cell_variance)),
  Variance_percent = 100 * cell_variance,
  Cumulative_percent = 100 * cumsum(cell_variance)
)

print(CELL.PCA.VARIANCE)

# Retain exactly five PCs
n_cell_pcs <- 5L
pc_names <- paste0("CellPC", seq_len(n_cell_pcs))

stopifnot(
  ncol(cell_pca$x) >= n_cell_pcs,
  cell_pca$sdev[n_cell_pcs] >
    cell_pca$sdev[1] * 1e-8
)

cell_scores <- as.data.frame(
  cell_pca$x[, seq_len(n_cell_pcs), drop = FALSE]
)

names(cell_scores) <- pc_names

stopifnot(
  identical(rownames(cell_scores), pheno_cell$Subject)
)

pheno_cell[pc_names] <- cell_scores

cat(
  "\nVariance explained by first five PCs:",
  sum(cell_variance[seq_len(n_cell_pcs)]) * 100,
  "%\n"
)

################################################################################
# 6. Build model and check participant alignment and design rank
################################################################################

formula_cell <- reformulate(
  c(
    "PrepregBMI", "TOBGROUP", "MaternalAge", "Hollingshead",
    "MJGROUP", "InfantSex", pc_names
  ),
  response = "Mvalue"
)

design_cell <- model.matrix(
  delete.response(terms(formula_cell)),
  data = pheno_cell
)

print(formula_cell)

if (qr(design_cell)$rank < ncol(design_cell)) {
  stop("Model is rank deficient. Inspect predictors before running EWAS.")
}

stopifnot(nrow(design_cell) > ncol(design_cell))

meth_cols_cell <- match(pheno_cell$Subject, meth_ids_new)

stopifnot(
  !anyNA(meth_cols_cell),
  identical(meth_ids_new[meth_cols_cell], pheno_cell$Subject)
)

# Check annotation now, before the long EWAS run
annot_cell <- as.data.frame(annot)

stopifnot(
  "probeID" %in% names(annot_cell),
  !anyDuplicated(annot_cell$probeID)
)

idx_cell <- match(rownames(M_mat), annot_cell$probeID)

if (all(is.na(idx_cell))) {
  stop("No probe IDs matched the annotation.")
}

print(table(Annotation_matched = !is.na(idx_cell)))

################################################################################
# 7. Robust regression function
#    Same rlm + HC0 standard errors + asymptotic z tests as before
################################################################################

fit_one_cell <- function(y) {
  
  tryCatch(
    {
      if (any(!is.finite(y))) {
        stop("Missing or non-finite M-values")
      }
      
      dat <- pheno_cell
      dat$Mvalue <- as.numeric(y)
      
      mod <- MASS::rlm(
        formula_cell,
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
        c("PrepregBMI", "TOBGROUP1"),
        c("Estimate", "Std. Error", "Pr(>|z|)"),
        drop = FALSE
      ]
      
      if (any(!is.finite(estimates))) {
        stop("Non-finite model estimates")
      }
      
      list(
        values = as.vector(t(estimates)),
        status = "OK"
      )
    },
    
    error = function(e) {
      list(
        values = rep(NA_real_, 6),
        status = paste("Error:", conditionMessage(e))
      )
    },
    
    # Preserve the previous handling of warnings
    warning = function(w) {
      list(
        values = rep(NA_real_, 6),
        status = paste("Warning:", conditionMessage(w))
      )
    }
  )
}

################################################################################
# 8. Save analysis setup, sample selection, and PCA
################################################################################

out_cell <- "Results/Model1_CellAdjusted_5PC_NoCIG"

dir.create(out_cell, recursive = TRUE, showWarnings = FALSE)

fwrite(
  sample_audit_cell,
  file.path(out_cell, "Sample_Inclusion.csv")
)

fwrite(
  pheno_cell,
  file.path(out_cell, "Phenotype_with_CellPCs.csv")
)

fwrite(
  CELL.PCA.VARIANCE,
  file.path(out_cell, "CellPC_Variance.csv")
)

fwrite(
  data.frame(
    Cell_type = rownames(cell_pca$rotation),
    cell_pca$rotation,
    row.names = NULL
  ),
  file.path(out_cell, "CellPC_Loadings.csv")
)

saveRDS(
  list(
    phenotype = pheno_cell,
    cell_pca = cell_pca,
    n_cell_pcs = n_cell_pcs,
    formula = formula_cell,
    sample_audit = sample_audit_cell
  ),
  file.path(out_cell, "Model_Setup.rds")
)

png(
  file.path(out_cell, "CellPC_Scree.png"),
  width = 1800, height = 1500, res = 250
)

plot(
  seq_along(cell_variance),
  100 * cell_variance,
  type = "b",
  pch = 19,
  xlab = "Cell-composition principal component",
  ylab = "Variance explained (%)",
  main = "Cell-composition PCA"
)

dev.off()

################################################################################
# 9. Run the updated EWAS
################################################################################

n_probes_cell <- nrow(M_mat)

result_matrix_cell <- matrix(
  NA_real_,
  nrow = n_probes_cell,
  ncol = 6,
  dimnames = list(
    NULL,
    c(
      "BMI_BETA", "BMI_SE", "BMI_P_VAL",
      "Tobacco_BETA", "Tobacco_SE", "Tobacco_P_VAL"
    )
  )
)

status_cell <- character(n_probes_cell)

for (i in seq_len(n_probes_cell)) {
  
  result_i <- fit_one_cell(M_mat[i, meth_cols_cell])
  
  result_matrix_cell[i, ] <- result_i$values
  status_cell[i] <- result_i$status
  
  if (i %% 10000L == 0L || i == n_probes_cell) {
    cat("Completed", i, "of", n_probes_cell, "probes\n")
  }
}

ALL.RES.MODEL1.CELL <- data.frame(
  probeID = rownames(M_mat),
  result_matrix_cell,
  Status = status_cell,
  stringsAsFactors = FALSE
)

rm(result_matrix_cell, status_cell, result_i)
gc()

################################################################################
# 10. Multiple-testing correction separately for BMI and tobacco
################################################################################

for (term in c("BMI", "Tobacco")) {
  
  p <- ALL.RES.MODEL1.CELL[[paste0(term, "_P_VAL")]]
  
  ALL.RES.MODEL1.CELL[[paste0(term, "_FDR")]] <-
    p.adjust(p, method = "BH", n = n_probes_cell)
  
  ALL.RES.MODEL1.CELL[[paste0(term, "_Bonferroni")]] <-
    p.adjust(p, method = "bonferroni", n = n_probes_cell)
}

fwrite(
  ALL.RES.MODEL1.CELL,
  file.path(out_cell, "All_Results_Unannotated.csv")
)

################################################################################
# 11. Add annotation using full probe IDs
################################################################################

annotation_cell <- annot_cell[
  idx_cell,
  setdiff(names(annot_cell), names(ALL.RES.MODEL1.CELL)),
  drop = FALSE
]

rownames(annotation_cell) <- NULL

ALL.RES.MODEL1.CELL <- cbind(
  ALL.RES.MODEL1.CELL,
  annotation_cell
)

ALL.RES.MODEL1.CELL$Annotation_matched <- !is.na(idx_cell)
ALL.RES.MODEL1.CELL$Genome_build <- "hg38"
ALL.RES.MODEL1.CELL$CpG <- sub(
  "_.*$", "", ALL.RES.MODEL1.CELL$probeID
)

################################################################################
# 12. Extract FDR hits and save results
################################################################################

BMI.FDR.MODEL1.CELL <- ALL.RES.MODEL1.CELL[
  which(ALL.RES.MODEL1.CELL$BMI_FDR < 0.05),
  ,
  drop = FALSE
]

Tobacco.FDR.MODEL1.CELL <- ALL.RES.MODEL1.CELL[
  which(ALL.RES.MODEL1.CELL$Tobacco_FDR < 0.05),
  ,
  drop = FALSE
]

BMI.FDR.MODEL1.CELL <- BMI.FDR.MODEL1.CELL[
  order(BMI.FDR.MODEL1.CELL$BMI_P_VAL), , drop = FALSE
]

Tobacco.FDR.MODEL1.CELL <- Tobacco.FDR.MODEL1.CELL[
  order(Tobacco.FDR.MODEL1.CELL$Tobacco_P_VAL), , drop = FALSE
]

fwrite(
  ALL.RES.MODEL1.CELL,
  file.path(out_cell, "All_Results_Annotated.csv")
)

fwrite(
  BMI.FDR.MODEL1.CELL,
  file.path(out_cell, "BMI_FDR_Hits.csv")
)

fwrite(
  Tobacco.FDR.MODEL1.CELL,
  file.path(out_cell, "Tobacco_FDR_Hits.csv")
)

fwrite(
  ALL.RES.MODEL1.CELL[
    ALL.RES.MODEL1.CELL$Status != "OK",
    c("probeID", "Status"),
    drop = FALSE
  ],
  file.path(out_cell, "Failed_Probes.csv")
)

save(
  ALL.RES.MODEL1.CELL,
  BMI.FDR.MODEL1.CELL,
  Tobacco.FDR.MODEL1.CELL,
  file = file.path(out_cell, "Model1_CellAdjusted_Results.RData")
)

################################################################################
# 13. Summary and top results
################################################################################

print(c(
  Participants = nrow(pheno_cell),
  Cell_PCs = n_cell_pcs,
  Probes = n_probes_cell,
  Failed_models = sum(ALL.RES.MODEL1.CELL$Status != "OK"),
  BMI_FDR_hits = nrow(BMI.FDR.MODEL1.CELL),
  Tobacco_FDR_hits = nrow(Tobacco.FDR.MODEL1.CELL)
))

cat("\nTobacco distribution in the final sample:\n")
print(table(pheno_cell$TOBGROUP))

cat("\nTop BMI results:\n")
print(head(
  ALL.RES.MODEL1.CELL[
    order(ALL.RES.MODEL1.CELL$BMI_P_VAL),
    c("probeID", "BMI_BETA", "BMI_SE", "BMI_P_VAL", "BMI_FDR")
  ],
  10
))

cat("\nTop tobacco results:\n")
print(head(
  ALL.RES.MODEL1.CELL[
    order(ALL.RES.MODEL1.CELL$Tobacco_P_VAL),
    c(
      "probeID", "Tobacco_BETA", "Tobacco_SE",
      "Tobacco_P_VAL", "Tobacco_FDR"
    )
  ],
  10
))


















################################################################################
# 14. QQ plots and p-value histograms: updated Model 1
################################################################################

stopifnot(
  exists("ALL.RES.MODEL1.CELL"),
  all(c("BMI_P_VAL", "Tobacco_P_VAL") %in%
        names(ALL.RES.MODEL1.CELL))
)

if (!requireNamespace("ENmix", quietly = TRUE)) {
  stop("ENmix is required for these QQ plots.")
}

fig_dir_m1 <- "Results/Model1_CellAdjusted_5PC_NoCIG/Figures"

dir.create(
  fig_dir_m1,
  recursive = TRUE,
  showWarnings = FALSE
)

plot_model1_cell <- function(p_values, exposure) {
  
  # Keep valid unadjusted p-values from all tested probes
  valid <- is.finite(p_values) &
    p_values >= 0 & p_values <= 1
  
  p <- p_values[valid]
  
  cat(
    exposure,
    "- valid p-values:", length(p),
    "- omitted:", sum(!valid), "\n"
  )
  
  if (!length(p)) {
    warning("No valid p-values for ", exposure)
    return(invisible(NULL))
  }
  
  # QQ plot: same ENmix settings as your previous analysis
  ENmix::p.qqplot(
    pmax(p, .Machine$double.xmin),
    outf = file.path(
      fig_dir_m1,
      paste0("qq.Model1_CellAdjusted.", exposure)
    ),
    outfmt = "jpg",
    draw.conf = TRUE,
    conf.col = "lightgray",
    conf.alpha = 0.95,
    pch = 20,
    col = "black",
    reducesize = 0
  )
  
  # P-value histogram
  jpeg(
    filename = file.path(
      fig_dir_m1,
      paste0("pvalue_histogram.Model1_CellAdjusted.", exposure, ".jpg")
    ),
    width = 1800,
    height = 1500,
    res = 300
  )
  
  on.exit(dev.off(), add = TRUE)
  
  hist(
    p,
    breaks = seq(0, 1, by = 0.02),
    main = paste("Model 1:", exposure, "(5 cell PCs)"),
    xlab = "Unadjusted p-value",
    ylab = "Number of probes",
    col = "steelblue",
    border = "white",
    xlim = c(0, 1)
  )
}

# BMI: QQ plot and histogram
plot_model1_cell(
  ALL.RES.MODEL1.CELL$BMI_P_VAL,
  "BMI"
)

# Tobacco: QQ plot and histogram
plot_model1_cell(
  ALL.RES.MODEL1.CELL$Tobacco_P_VAL,
  "Tobacco"
)

cat("\nPlots saved in:", fig_dir_m1, "\n")


###################################



















