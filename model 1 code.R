setwd("C:/Users/ppate91/OneDrive - Emory University/1. Priyadarshni Patel/Projects/BAMBAM BMI")

# Confirm the working directory
getwd()

# load bmi and tobacco files
# Carmen BMI Weight Gain vars
# BB2 SRNT Data_052925


# load DNAm file
DNAm_file <- as.data.frame(betas.noob.bmiq.filter2.combat)


# merge and make pheno data

pheno <- merge(
  bmi_file[, c("Subject", "PrepregBMI")],
  tobacco_file[, c(
    "Subject", "TOBGROUP", "MJGROUP",
    "MinorityStatus", "MaternalAge", "Parity", "Hollingshead"
  )],
  by = "Subject"
)

# Keep participants with DNAm data
pheno <- pheno[pheno$Subject %in% colnames(DNAm_file), ]


# Standardize IDs
pheno$Subject <- trimws(as.character(pheno$Subject))
colnames(DNAm_file) <- trimws(colnames(DNAm_file))

# Inspect ID formats
head(pheno$Subject)
head(colnames(DNAm_file))

# IDs absent from DNAm columns
setdiff(pheno$Subject, colnames(DNAm_file))


pheno <- pheno[
  !is.na(pheno$Subject) &
    pheno$Subject %in% colnames(DNAm_file),
  ,
  drop = FALSE
]

# Stop if no IDs match
stopifnot(nrow(pheno) > 0)

DNAm_mat <- as.matrix(
  DNAm_file[, pheno$Subject, drop = FALSE]
)

stopifnot(identical(pheno$Subject, colnames(DNAm_mat)))

nrow(pheno)


# Align DNAm columns with phenotype rows
DNAm_mat <- as.matrix(DNAm_file[, pheno$Subject, drop = FALSE])

stopifnot(identical(pheno$Subject, colnames(DNAm_mat)))

# Check sample size and missing values
nrow(pheno)
colSums(is.na(pheno))

# make data frame
DNAm_mat<- as.data.frame(DNAm_mat)

#pheno and DNAm_mat has 176 participants


# Check dimensions: CpGs × participants
dim(DNAm_mat)
nrow(pheno)

#> dim(DNAm_mat)
#[1] 841841    176
#> nrow(pheno)
#[1] 176


# add GWG variable 
pheno$AvgGainPerWk.Preg <- bmi_file$AvgGainPerWk.Preg[
  match(
    trimws(as.character(pheno$Subject)),
    trimws(as.character(bmi_file$Subject))
  )
]


# check pheno data

vars <- c("PrepregBMI", "TOBGROUP", "MaternalAge", "Hollingshead")

str(pheno[, vars])
summary(pheno[, vars])

# Factor levels (NULL means the variable is not a factor)
lapply(pheno[, vars], levels)

# Observed values and counts for tobacco group and Hollingshead
table(pheno$TOBGROUP, useNA = "ifany")
table(pheno$Hollingshead, useNA = "ifany")


# complete set

# Complete cases for the four model variables only
vars <- c("PrepregBMI", "TOBGROUP", "MaternalAge", "Hollingshead")
keep <- complete.cases(pheno[, vars])

pheno_analysis <- pheno[keep, , drop = FALSE]

# Code categorical variables; reference category = 0
pheno_analysis$TOBGROUP <- factor(
  pheno_analysis$TOBGROUP, levels = c(0, 1)
)
pheno_analysis$Hollingshead <- factor(
  pheno_analysis$Hollingshead, levels = c(0, 1)
)

# Verify coding and unique participant IDs
stopifnot(
  !anyNA(pheno_analysis[, vars]),
  !anyDuplicated(pheno_analysis$Subject),
  !anyDuplicated(colnames(DNAm_mat)),
  nrow(pheno_analysis) > 0
)

# Subset and convert back to a matrix
DNAm_analysis <- as.matrix(
  DNAm_mat[, pheno_analysis$Subject, drop = FALSE]
)

# Verify numeric values and identical participant order
stopifnot(
  is.numeric(DNAm_analysis),
  identical(pheno_analysis$Subject, colnames(DNAm_analysis))
)

# Report sample size
c(
  Original = nrow(pheno),
  Retained = nrow(pheno_analysis),
  Excluded = sum(!keep)
)

# Check groups after exclusions
table(pheno_analysis$TOBGROUP, useNA = "ifany")
table(pheno_analysis$Hollingshead, useNA = "ifany")

# Check methylation data
dim(DNAm_analysis)                       # CpGs × participants
range(DNAm_analysis, na.rm = TRUE)
sum(!is.finite(DNAm_analysis))           # Missing or infinite values
head(rownames(DNAm_analysis))

# Build design matrix for the planned model
design <- model.matrix(
  ~ PrepregBMI + TOBGROUP + MaternalAge + Hollingshead,
  data = pheno_analysis
)

# Check that all model coefficients can be estimated
stopifnot(qr(design)$rank == ncol(design))
colnames(design)

###############################################################


# 1. Verify beta values and participant alignment
stopifnot(
  is.numeric(DNAm_analysis),
  all(is.finite(DNAm_analysis)),
  all(DNAm_analysis >= 0 & DNAm_analysis <= 1),
  identical(pheno_analysis$Subject, colnames(DNAm_analysis))
)

# 2. Count values affected by the boundary adjustment
epsilon <- 1e-6

sum(DNAm_analysis < epsilon | DNAm_analysis > (1 - epsilon))

# 3. Create M-values, preserving the original beta matrix
M_mat <- DNAm_analysis

M_mat[M_mat < epsilon] <- epsilon
M_mat[M_mat > (1 - epsilon)] <- 1 - epsilon

M_mat <- log2(M_mat / (1 - M_mat))

# 4. Verify conversion
stopifnot(
  all(is.finite(M_mat)),
  identical(colnames(M_mat), pheno_analysis$Subject),
  identical(rownames(M_mat), rownames(DNAm_analysis))
)

dim(M_mat)       # Expected: 841841 × 170
range(M_mat)

#################################################################

# test 1 cpg

library(MASS)
library(sandwich)
library(lmtest)

# Prepare one CpG
test_data <- pheno_analysis
test_data$Mvalue <- as.numeric(M_mat[1, ])

# Fit the mutually adjusted model
fit_test <- rlm(
  Mvalue ~ PrepregBMI + TOBGROUP + MaternalAge + Hollingshead,
  data = test_data,
  maxit = 200
)

# Check convergence before calculating results
stopifnot(isTRUE(fit_test$converged))

# HC0 robust standard errors and asymptotic z tests
test_results <- coeftest(
  fit_test,
  vcov. = vcovHC(fit_test, type = "HC0"),
  df = Inf
)

rownames(M_mat)[1]
test_results

# Extract both primary exposures
test_results[
  c("PrepregBMI", "TOBGROUP1"),
  c("Estimate", "Std. Error", "Pr(>|z|)"),
  drop = FALSE
]


####################################################################################
###############################################################################
#  Remove probes starting with "ch" BEFORE running the EWAS
#    M_mat has probes in rows and participants in columns
###############################################################################

remove_ch <- grepl("^ch", rownames(M_mat), ignore.case = TRUE)

cat("Probes before filtering:", nrow(M_mat), "\n")
cat("Probes starting with ch removed:", sum(remove_ch), "\n")

M_mat <- M_mat[!remove_ch, , drop = FALSE]

cat("Probes retained:", nrow(M_mat), "\n")

stopifnot(
  nrow(M_mat) > 0,
  !any(grepl("^ch", rownames(M_mat), ignore.case = TRUE)),
  identical(colnames(M_mat), as.character(pheno_analysis$Subject))
)

rm(remove_ch)
gc()






















# run the EWAS


################################################################################
# Load packages

library(data.table)
library(MASS)
library(sandwich)
library(lmtest)
library(parallel)

################################################################################
# Prepare methylation matrix
# Rows = participants; columns = CpGs

mvalue_matrix <- t(M_mat)

rownames(pheno_analysis) <- pheno_analysis$Subject

stopifnot(
  identical(rownames(pheno_analysis), rownames(mvalue_matrix))
)

################################################################################
# Robust regression function
# Model: Mvalue ~ PrepregBMI + TOBGROUP + MaternalAge + Hollingshead

RLMtest1 <- function(meth_matrix, methcol, exposure, X1, X2, X3) {
  
  tryCatch(
    {
      mod <- rlm(
        meth_matrix[, methcol] ~ exposure + X1 + X2 + X3,
        maxit = 200
      )
      
      if (!isTRUE(mod$converged)) {
        stop("Model did not converge")
      }
      
      cf <- coeftest(
        mod,
        vcov. = vcovHC(mod, type = "HC0"),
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
      return(rep(NA_real_, 6))
    },
    
    warning = function(w) {
      message("Warning at CpG ", methcol, ": ", conditionMessage(w))
      return(rep(NA_real_, 6))
    }
  )
}

################################################################################
# Run mutually adjusted EWAS
# mc.cores = 1 is required for mclapply on Windows

ind.res1 <- mclapply(
  setNames(
    seq_len(ncol(mvalue_matrix)),
    colnames(mvalue_matrix)
  ),
  RLMtest1,
  meth_matrix = mvalue_matrix,
  exposure = pheno_analysis$PrepregBMI,
  X1 = pheno_analysis$TOBGROUP,
  X2 = pheno_analysis$MaternalAge,
  X3 = pheno_analysis$Hollingshead,
  mc.cores = 1
)

################################################################################
# Process results

all.results <- as.data.table(do.call(rbind, ind.res1))

setnames(
  all.results,
  c(
    "BMI_BETA", "BMI_SE", "BMI_P_VAL",
    "Tobacco_BETA", "Tobacco_SE", "Tobacco_P_VAL"
  )
)

all.results[, probeID := names(ind.res1)]

setcolorder(
  all.results,
  c(
    "probeID",
    "BMI_BETA", "BMI_SE", "BMI_P_VAL",
    "Tobacco_BETA", "Tobacco_SE", "Tobacco_P_VAL"
  )
)

################################################################################
# Separate result tables for BMI and tobacco

all.results.BMI <- all.results[, .(
  probeID,
  BETA = BMI_BETA,
  SE = BMI_SE,
  P_VAL = BMI_P_VAL
)]

all.results.Tobacco <- all.results[, .(
  probeID,
  BETA = Tobacco_BETA,
  SE = Tobacco_SE,
  P_VAL = Tobacco_P_VAL
)]

# Multiple-testing correction separately for each exposure
all.results.BMI[, FDR := p.adjust(P_VAL, method = "fdr")]
all.results.BMI[, Bonferroni := p.adjust(P_VAL, method = "bonferroni")]

all.results.Tobacco[, FDR := p.adjust(P_VAL, method = "fdr")]
all.results.Tobacco[, Bonferroni := p.adjust(P_VAL, method = "bonferroni")]

################################################################################
# Inspect results

table(all.results.BMI$FDR < 0.05, useNA = "always")
table(all.results.Tobacco$FDR < 0.05, useNA = "always")

head(all.results.BMI[order(P_VAL)])
head(all.results.Tobacco[order(P_VAL)])

# Number of CpGs without usable results
sum(is.na(all.results.BMI$P_VAL))
sum(is.na(all.results.Tobacco$P_VAL))

################################################################################
# Save results

dir.create("Results", showWarnings = FALSE)

fwrite(
  all.results.BMI,
  "Results/BAMBAM_BMI_RLM_Mvalues.csv"
)

fwrite(
  all.results.Tobacco,
  "Results/BAMBAM_Tobacco_RLM_Mvalues.csv"
)



################################################################################

#QQ plot and histogram

library(ENmix)

# Create output folder
dir.create("Results/Figures", recursive = TRUE, showWarnings = FALSE)

# Function to create both plots
plot_ewas <- function(results, exposure) {
  
  # Keep valid p-values
  p <- results$P_VAL
  p <- p[is.finite(p) & p >= 0 & p <= 1]
  
  stopifnot(length(p) > 0)
  
  # Avoid infinite -log10(p) if a p-value rounded to zero
  p_qq <- pmax(p, .Machine$double.xmin)
  
  # QQ plot: follows your lab's ENmix example
  ENmix::p.qqplot(
    p_qq,
    outf = file.path("Results/Figures", paste0("qq.", exposure)),
    outfmt = "jpg",
    draw.conf = TRUE,
    conf.col = "lightgray",
    conf.alpha = .95,
    pch = 20,
    col = "black",
    reducesize = 0
  )
  
  # P-value histogram
  jpeg(
    filename = file.path(
      "Results/Figures",
      paste0("pvalue_histogram.", exposure, ".jpg")
    ),
    width = 1800,
    height = 1500,
    res = 300
  )
  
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
  
  dev.off()
}

# BMI plots
plot_ewas(all.results.BMI, "BMI")

# Tobacco plots
plot_ewas(all.results.Tobacco, "Tobacco")


#######################################################################################################


#annotation


# Create a writable package library
user_lib <- file.path(
  Sys.getenv("LOCALAPPDATA"),
  "R", "win-library", "4.3"
)

dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(user_lib, .libPaths()))

# Install the GitHub installer if needed
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages(
    "remotes",
    lib = user_lib,
    repos = "https://cloud.r-project.org"
  )
}

# Install annotation from the maintainer's repository
remotes::install_github(
  "jokergoo/IlluminaHumanMethylationEPICv2anno.20a1.hg38",
  lib = user_lib,
  upgrade = "never",
  build_vignettes = FALSE
)

# Load and check
library(minfi)
library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)

anno <- as.data.frame(
  minfi::getAnnotation(
    IlluminaHumanMethylationEPICv2anno.20a1.hg38
  )
)

anno$probeID <- rownames(anno)

dim(anno)
head(anno$probeID)





################################################################################
# 1. Select annotation fields

annotation_cols <- c(
  "probeID", "chr", "pos", "strand",
  "UCSC_RefGene_Name", "UCSC_RefGene_Group",
  "Relation_to_Island"
)

# Check that the required columns exist
missing_cols <- setdiff(annotation_cols, names(anno))

if (length(missing_cols) > 0) {
  stop("Missing annotation columns: ", paste(missing_cols, collapse = ", "))
}

annot <- anno[, annotation_cols, drop = FALSE]

stopifnot(!anyDuplicated(annot$probeID))

################################################################################
# 2. Combine BMI and tobacco results by probe ID

bmi_res <- as.data.frame(all.results.BMI)
tob_res <- as.data.frame(all.results.Tobacco)

stopifnot(
  !anyDuplicated(bmi_res$probeID),
  !anyDuplicated(tob_res$probeID),
  setequal(bmi_res$probeID, tob_res$probeID)
)

# Align tobacco results to BMI results
tob_res <- tob_res[
  match(bmi_res$probeID, tob_res$probeID),
  ,
  drop = FALSE
]

ALL.RES <- data.frame(
  probeID = bmi_res$probeID,
  BMI_BETA = bmi_res$BETA,
  BMI_SE = bmi_res$SE,
  BMI_P_VAL = bmi_res$P_VAL,
  BMI_FDR = bmi_res$FDR,
  BMI_Bonferroni = bmi_res$Bonferroni,
  Tobacco_BETA = tob_res$BETA,
  Tobacco_SE = tob_res$SE,
  Tobacco_P_VAL = tob_res$P_VAL,
  Tobacco_FDR = tob_res$FDR,
  Tobacco_Bonferroni = tob_res$Bonferroni,
  stringsAsFactors = FALSE
)

################################################################################
# 3. Add annotation using full probe IDs, including suffixes

idx <- match(ALL.RES$probeID, annot$probeID)

table(Annotation_matched = !is.na(idx))

if (all(is.na(idx))) {
  stop("No probe IDs matched the annotation.")
}

matched_annot <- annot[
  idx,
  setdiff(names(annot), "probeID"),
  drop = FALSE
]

rownames(matched_annot) <- NULL

ALL.RES <- cbind(ALL.RES, matched_annot)

ALL.RES$Annotation_matched <- !is.na(idx)
ALL.RES$Genome_build <- "hg38"

# Conventional CpG name for reference; retain full probeID
ALL.RES$CpG <- sub("_.*$", "", ALL.RES$probeID)

# Inspect unmatched probes, if any
head(ALL.RES$probeID[!ALL.RES$Annotation_matched], 20)

################################################################################
# 4. Extract FDR and suggestive hits

# FDR < 0.05 for either BMI or tobacco
FDR.RES <- ALL.RES[
  which(ALL.RES$BMI_FDR < 0.05 |
          ALL.RES$Tobacco_FDR < 0.05),
  ,
  drop = FALSE
]

# Raw p < 1e-5 for either exposure: your lab's suggestive threshold
SIG.RES <- ALL.RES[
  which(ALL.RES$BMI_P_VAL < 1e-5 |
          ALL.RES$Tobacco_P_VAL < 1e-5),
  ,
  drop = FALSE
]

# Exposure-specific FDR hits
BMI.FDR.RES <- ALL.RES[
  which(ALL.RES$BMI_FDR < 0.05),
  ,
  drop = FALSE
]

Tobacco.FDR.RES <- ALL.RES[
  which(ALL.RES$Tobacco_FDR < 0.05),
  ,
  drop = FALSE
]

BMI.FDR.RES <- BMI.FDR.RES[
  order(BMI.FDR.RES$BMI_P_VAL), , drop = FALSE
]

Tobacco.FDR.RES <- Tobacco.FDR.RES[
  order(Tobacco.FDR.RES$Tobacco_P_VAL), , drop = FALSE
]

# Counts refer to full probe IDs
c(
  Total_probes = nrow(ALL.RES),
  Annotation_matched = sum(ALL.RES$Annotation_matched),
  BMI_FDR_hits = nrow(BMI.FDR.RES),
  Tobacco_FDR_hits = nrow(Tobacco.FDR.RES),
  Either_exposure_FDR_hits = nrow(FDR.RES),
  Either_exposure_suggestive_hits = nrow(SIG.RES)
)

################################################################################
# 5. View top annotated results

# Top 10 BMI results
head(
  ALL.RES[
    order(ALL.RES$BMI_P_VAL),
    c("probeID", "chr", "pos", "UCSC_RefGene_Name",
      "UCSC_RefGene_Group", "BMI_BETA", "BMI_P_VAL", "BMI_FDR")
  ],
  10
)

# Top 10 tobacco results
head(
  ALL.RES[
    order(ALL.RES$Tobacco_P_VAL),
    c("probeID", "chr", "pos", "UCSC_RefGene_Name",
      "UCSC_RefGene_Group", "Tobacco_BETA",
      "Tobacco_P_VAL", "Tobacco_FDR")
  ],
  10
)

################################################################################
# 6. Save annotated results

dir.create(
  "Results/Annotation",
  recursive = TRUE,
  showWarnings = FALSE
)

data.table::fwrite(
  ALL.RES,
  "Results/Annotation/BAMBAM_All_EWAS_Annotated_hg38.csv"
)

data.table::fwrite(
  FDR.RES,
  "Results/Annotation/BAMBAM_FDR_Hits_Annotated_hg38.csv"
)

data.table::fwrite(
  SIG.RES,
  "Results/Annotation/BAMBAM_Suggestive_Hits_Annotated_hg38.csv"
)

data.table::fwrite(
  BMI.FDR.RES,
  "Results/Annotation/BAMBAM_BMI_FDR_Hits_Annotated_hg38.csv"
)

data.table::fwrite(
  Tobacco.FDR.RES,
  "Results/Annotation/BAMBAM_Tobacco_FDR_Hits_Annotated_hg38.csv"
)

save(
  ALL.RES, FDR.RES, SIG.RES, BMI.FDR.RES, Tobacco.FDR.RES,
  file = "Results/Annotation/BAMBAM_Annotated_EWAS_hg38.RData"
)

#########################################################################################################################

# list of genes

# Extract gene annotations for significant BMI probes
BMI_genes <- ALL.RES$UCSC_RefGene_Name[
  which(ALL.RES$BMI_FDR < 0.05)
]

# Split multiple genes per probe and remove duplicates/blanks
BMI_genes <- trimws(unlist(strsplit(
  as.character(BMI_genes), split = ";", fixed = TRUE
)))

BMI_genes <- sort(unique(
  BMI_genes[!is.na(BMI_genes) & nzchar(BMI_genes)]
))

# Display just the genes, one per line
cat(BMI_genes, sep = "\n")

# Copy to clipboard on Windows
writeLines(BMI_genes, "clipboard")

























































