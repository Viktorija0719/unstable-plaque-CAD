rm(list = ls())

# Load libraries
library(tidyverse)
library(pROC)
library(caret)

set.seed(42)


# --- 1. Load data ---
clinical_file <- "data/processed/clinical/stability_meta_imputed_johnsont.csv"
status_file   <- "data/processed/status/stability_status_1.csv"
mirna_file    <- "data/processed/mirna/stability_tmm_normalized_adj_sex_age_data.csv"
#mirna_file    <- "data/processed/mirna/stability_tmm_normalized_data.csv"


clinical_df <- read.csv(clinical_file)
status_df   <- read.csv(status_file)
mirna_df    <- read.csv(mirna_file, row.names = 1)

# --- 2. Preprocess and merge ---
clinical_df$sample <- as.character(clinical_df$sample)
status_df$sample   <- as.character(status_df$sample)

# Merge status + clinical
merged_df <- inner_join(status_df, clinical_df, by = "sample")

# Prepare miRNA
mirna_t <- as.data.frame(t(mirna_df))  # transpose
mirna_t$sample <- rownames(mirna_t)
mirna_subset <- mirna_t %>%
  select(sample, `hsa-miR-191-5p`) %>%
  filter(sample %in% merged_df$sample)

# Merge all together
full_data <- inner_join(merged_df, mirna_subset, by = "sample")

# Select clinical variables
clinical_vars <- c("Age", "Sex", "WBC", "RBC", "HGB", "HCT", "PLT",
                   "NE_abs", "LY_abs", "MO_abs", "Eo_Abs", 
                   "Total_cholesterol", "LDL", "HDL", "TG", 
                   "Creatinine", "ALAT", "ASAT", "Glucose", "HbA1c")



# clinical_vars <- c("Age", "Sex",
#                    "Total_cholesterol", "LDL", "HDL", "TG", 
#                    "Creatinine", "ALAT", "ASAT", "Glucose", "HbA1c"
#                    )


# --- 3. Build models and compute ROC ---

# Prepare datasets
df_miRNA_only <- full_data %>%
  select(status, `hsa-miR-191-5p`) %>%
  mutate(status = factor(status))

df_clinical_only <- full_data %>%
  select(status, all_of(clinical_vars)) %>%
  mutate(status = factor(status))

df_combined <- full_data %>%
  select(status, all_of(clinical_vars), `hsa-miR-191-5p`) %>%
  mutate(status = factor(status))

# Fit models
model_miRNA    <- glm(status ~ ., data = df_miRNA_only,    family = binomial)
model_clinical <- glm(status ~ ., data = df_clinical_only, family = binomial)
model_combined <- glm(status ~ ., data = df_combined,      family = binomial)

# Predictions
pred_miRNA    <- predict(model_miRNA,    type = "response")
pred_clinical <- predict(model_clinical, type = "response")
pred_combined <- predict(model_combined, type = "response")

# ROC
roc_miRNA    <- roc(df_miRNA_only$status,    pred_miRNA)
roc_clinical <- roc(df_clinical_only$status, pred_clinical)
roc_combined <- roc(df_combined$status,      pred_combined)

# --- 4. Plot comparative ROC ---
plot(roc_miRNA, col = "darkred", lwd = 2, main = "")
plot(roc_clinical, col = "darkblue", lwd = 2, add = TRUE)
plot(roc_combined, col = "darkgreen", lwd = 2, add = TRUE)

legend("bottomright",
       legend = c(
         paste0("miR-191-5p  (AUC = ", round(auc(roc_miRNA), 3), ")"),
         paste0("Clinical data (AUC = ", round(auc(roc_clinical), 3), ")"),
         paste0("Clinical data + miR-191-5p (AUC = ", round(auc(roc_combined), 3), ")")
       ),
       col = c("darkred", "darkblue", "darkgreen"),
       lwd = 2)










# --- 5. Extract and print model parameter tables ---

# Helper function to extract tidy coefficient tables
get_model_summary <- function(model, model_name) {
  summary_df <- as.data.frame(summary(model)$coefficients)
  summary_df <- tibble::rownames_to_column(summary_df, "Variable")
  colnames(summary_df) <- c("Variable", "Estimate", "Std.Error", "Z.value", "P.value")
  summary_df$Model <- model_name
  return(summary_df)
}

# Extract from all 3 models
params_miRNA    <- get_model_summary(model_miRNA, "miR-191-5p only")
params_clinical <- get_model_summary(model_clinical, "Clinical only")
params_combined <- get_model_summary(model_combined, "Combined")

# Combine all
all_params <- bind_rows(params_miRNA, params_clinical, params_combined)

# View as formatted table (optional)
print(all_params, n = Inf)  # Print full table










# --- 6. Function to compute classification metrics ---

# Threshold = 0.5 for binary classification
get_metrics <- function(true_labels, predicted_probs, model_name, threshold = 0.5) {
  predicted_classes <- ifelse(predicted_probs >= threshold, 1, 0)
  cm <- confusionMatrix(factor(predicted_classes), factor(true_labels), positive = "1")
  
  acc  <- cm$overall["Accuracy"]
  sens <- cm$byClass["Sensitivity"]
  spec <- cm$byClass["Specificity"]
  prec <- cm$byClass["Precision"]
  f1   <- cm$byClass["F1"]
  mcc  <- mcc(predicted_classes, as.numeric(as.character(true_labels)))
  
  tibble(
    Model = model_name,
    Accuracy = round(acc, 3),
    Sensitivity = round(sens, 3),
    Specificity = round(spec, 3),
    Precision = round(prec, 3),
    F1_Score = round(f1, 3),
    MCC = round(mcc, 3)
  )
}

# --- 7. Compute metrics for each model ---

# Define MCC manually
mcc <- function(pred, true) {
  TP <- sum(pred == 1 & true == 1)
  TN <- sum(pred == 0 & true == 0)
  FP <- sum(pred == 1 & true == 0)
  FN <- sum(pred == 0 & true == 1)
  numerator <- (TP * TN) - (FP * FN)
  denominator <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  if (denominator == 0) return(0)
  return(numerator / denominator)
}

# Compute metrics
metrics_miRNA    <- get_metrics(df_miRNA_only$status,    pred_miRNA,    "miR-191-5p only")
metrics_clinical <- get_metrics(df_clinical_only$status, pred_clinical, "Clinical only")
metrics_combined <- get_metrics(df_combined$status,      pred_combined, "Combined")

# Combine results
metrics_all <- bind_rows(metrics_miRNA, metrics_clinical, metrics_combined)

# Print as table
print(metrics_all)






# Optional: Export
#write.csv(metrics_all, "model_classification_metrics.csv", row.names = FALSE)

# Optional: Plot
metrics_long <- metrics_all %>%
  pivot_longer(-Model, names_to = "Metric", values_to = "Value")

ggplot(metrics_long, aes(x = Metric, y = Value, fill = Model)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal() +
  labs(title = "Classification Metrics for Each Model") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

