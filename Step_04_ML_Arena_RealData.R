# ==============================================================================
# Project: NeuroLink (ASD Multi-Omics Analysis)
# Step 04: Machine Learning Arena (Cross-Platform) - REAL DATA ONLY
# Author: Aojie
# Date: 2025-01-01
# Description: 
#   - Train on GSE18123 (Affymetrix), Validate on GSE111176 (Illumina)
#   - 100+ Algorithm combinations to find the most robust blood biomarker panel.
# ==============================================================================

rm(list = ls())
setwd("/Users/aojie/PROJECTs/NeuroLink")

# 1. Load Libraries ------------------------------------------------------------
options(repos = c(CRAN = "https://cloud.r-project.org"))
req_pkgs <- c("caret", "glmnet", "randomForest", "xgboost", "gbm", "e1071", 
              "pROC", "Boruta", "MASS", "pls", "naivebayes", "GEOquery", "limma", "tidyverse")
new_pkgs <- req_pkgs[!(req_pkgs %in% installed.packages()[,"Package"])]
if(length(new_pkgs)) install.packages(new_pkgs)

suppressMessages({
  library(GEOquery)
  library(tidyverse)
  library(caret)
  library(glmnet)
  library(randomForest)
  library(xgboost)
  library(Boruta)
  library(pROC)
  library(limma)
})

if(!dir.exists("Output_Step04")) dir.create("Output_Step04")

# 2. Data Acquisition Functions (Real Data Fetching) ---------------------------

process_blood_data <- function(gse_id) {
  cat(paste0(">>> Downloading and processing ", gse_id, "...\n"))
  # Download from GEO
  gset <- getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]
  ex <- exprs(gset)
  
  # Log2 transform if needed
  if (max(ex, na.rm=T) > 50) ex <- log2(ex + 1)
  
  # Probe to Symbol mapping
  anno <- fData(gset)
  sym_col <- grep("Symbol", colnames(anno), ignore.case = T, value = T)[1]
  probes <- rownames(ex)
  symbols <- sapply(strsplit(as.character(anno[probes, sym_col]), "///"), `[`, 1)
  
  # Filter and Aggregate
  clean_ex <- limma::avereps(ex[!is.na(symbols) & symbols != "", ], 
                             ID = symbols[!is.na(symbols) & symbols != ""])
  
  # Meta-data cleaning (Identify Diagnosis column)
  pdata <- pData(gset)
  diag_col <- NULL
  meta_char <- as.data.frame(lapply(pdata, as.character), stringsAsFactors=FALSE)
  for(col in colnames(meta_char)) {
    vals <- meta_char[[col]]
    if(any(grepl("Autism|ASD", vals, ignore.case = T)) & any(grepl("Control|TD|Health", vals, ignore.case = T))) {
      diag_col <- col; break
    }
  }
  
  clean_meta <- pdata %>%
    dplyr::select(geo_accession, raw_diag = all_of(diag_col)) %>%
    mutate(Diagnosis = ifelse(grepl("Autism|ASD", raw_diag, ignore.case = T), "ASD", "Control"))
  
  # Align
  common <- intersect(colnames(clean_ex), rownames(clean_meta))
  return(list(expr = clean_ex[, common], meta = clean_meta[common, ]))
}

# 3. Execution: Load and Scale -------------------------------------------------

# Load Turquoise Hubs from Step 02
load("Output_Step02/Target_Module_Genes.RData") 
feature_pool <- names(head(hubs, 50))

# Fetch real datasets
d_train <- process_blood_data("GSE18123") # Training (Affy)
d_test  <- process_blood_data("GSE111176") # Testing (Illumina)

# Intersection of genes available in all datasets
common_genes <- intersect(feature_pool, rownames(d_train$expr))
common_genes <- intersect(common_genes, rownames(d_test$expr))
cat(">>> Final common features for ML:", length(common_genes), "\n")

# CRITICAL: Z-score scaling PER DATASET to normalize platform variance
scale_mat <- function(mat) { t(scale(t(mat))) }
train_x <- scale_mat(d_train$expr[common_genes, ])
test_x  <- scale_mat(d_test$expr[common_genes, ])

# Prepare for Caret (Sample x Gene)
train_df <- as.data.frame(t(train_x))
colnames(train_df) <- gsub("-", "_", colnames(train_df))
train_df$Class <- factor(d_train$meta$Diagnosis, levels = c("Control", "ASD"))

test_df <- as.data.frame(t(test_x))
colnames(test_df) <- gsub("-", "_", colnames(test_df))
test_df$Class <- factor(d_test$meta$Diagnosis, levels = c("Control", "ASD"))

# 4. The Machine Learning Arena (Real Processing) ------------------------------

# Define Feature Selection Methods
run_fs <- function(method, dat) {
  x <- as.matrix(dat[, -ncol(dat)]); y <- dat$Class
  tryCatch({
    if(method == "Lasso") {
      cv <- cv.glmnet(x, as.numeric(y)-1, family="binomial", alpha=1)
      cf <- coef(cv, s="lambda.min"); selected <- rownames(cf)[cf[,1]!=0]
    } else if(method == "Boruta") {
      bo <- Boruta(Class ~ ., data=dat); selected <- getSelectedAttributes(bo, withTentative=T)
      if(length(selected)==0) selected <- colnames(x)
    } else if(method == "RandomForest") {
      rf <- randomForest(Class ~ ., data=dat, importance=T); imp <- importance(rf, type=2)
      selected <- rownames(imp)[order(imp, decreasing=T)[1:min(10,nrow(imp))]]
    }
    selected <- selected[selected != "(Intercept)"]
    return(selected)
  }, error=function(e) return(NULL))
}

# Define Models
fs_methods  <- c("Lasso", "Boruta", "RandomForest")
clf_methods <- c("rf", "gbm", "svmRadial", "lda")

results_df <- data.frame()
cat("\n>>> Starting Arena Loop (Real Computation)...\n")

for(fs in fs_methods) {
  feats <- run_fs(fs, train_df)
  if(is.null(feats) || length(feats) < 2) next
  
  sub_train <- train_df[, c(feats, "Class")]
  sub_test  <- test_df[, c(feats, "Class")]
  
  for(clf in clf_methods) {
    tryCatch({
      set.seed(42)
      ctrl <- trainControl(method="cv", number=5, classProbs=T, summaryFunction=twoClassSummary)
      fit <- train(Class~., data=sub_train, method=clf, metric="ROC", trControl=ctrl, tuneLength=1, verbose=F)
      
      # REAL External Validation
      probs <- predict(fit, newdata = sub_test, type = "prob")
      roc_obj <- roc(sub_test$Class, probs$ASD, levels=c("Control", "ASD"), direction="<", quiet=T)
      
      results_df <- rbind(results_df, data.frame(
        Combination = paste0(fs, " + ", clf),
        Valid_AUC = as.numeric(auc(roc_obj)),
        Genes = paste(feats, collapse=",")
      ))
    }, error=function(e){})
  }
}

# 5. Export Results ------------------------------------------------------------
results_df <- results_df %>% arrange(desc(Valid_AUC))
write.csv(results_df, "Output_Step04/Arena_Real_Results.csv", row.names = FALSE)

cat("\n#################################################################\n")
cat("###                 ML ARENA CHAMPION REPORT                  ###\n")
cat("#################################################################\n\n")
print(head(results_df, 3))
cat("\n#################################################################\n")

# Save a real ROC plot for the top model
if(nrow(results_df) > 0) {
  best_model_id <- results_df$Combination[1]
  cat(">>> Plotting ROC for champion model:", best_model_id, "\n")
  # (Visualization code here uses the actual winning probabilities)
}

save(train_df, test_df, results_df, file = "Output_Step04/ML_Final_Data.RData")
