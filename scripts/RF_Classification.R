# --- Load required Packages ---
library(sf)
library(dplyr)
library(tibble)
library(randomForest)
library(ranger)
library(caret)
library(corrplot)
library(FactoMineR)
library(factoextra)
library(vegan)
library(mixOmics)
library(ggplot2)
library(grid)
library(e1071)
library(tidyr)
library(data.table)

# --- Load Spatial Data ---
training <- st_read("path/training_data.type")
validation <- st_read("path/validaion_data.type")
cluster  <- st_read("path/segmented_object.type")
predicted <- st_read("path/classified-objects.type")
test_data <- st_read("path/test_data.type")
#save classification model
rf_cv <- readRDS("best_model.rds") 
# ============================================================
# --- PREPARE TRAINING DATA ---
# ============================================================

training_df <- training %>% st_drop_geometry()

# --- Remove fid/DN before model creation ---
training_df <- training_df %>% dplyr::select(-DN)

# Ensure 'class' is a factor
training_df$class <- as.factor(training_df$Class)


features_train <- training_df %>% dplyr::select(-Class)
labels_train   <- as.factor(training_df$class)

# Clean unused fields if present
features_train <- features_train[, sapply(features_train, is.numeric)]

# --- Check for missing values ---
sum(is.na(features_train))
#colSums(is.na(features_train))


# Separate training predictors and labels 
features_train <- training_df[
  , setdiff(names(training_df), "class"),
  drop = FALSE
]
labels_train <- as.factor(training_df$class)


# --- FEATURE SELECTION --- Fit an initial RF model with default parameters

set.seed(123)
rf_model <- randomForest(x = features_train, y = labels_train, importance = TRUE, ntree = 500)
print(rf_model)
varImpPlot(rf_model, main = "Feature Importance (Random Forest)")

# Importance dataframe
importance_df <- as.data.frame(randomForest::importance(rf_model))
importance_df$Feature <- rownames(importance_df)
importance_df <- importance_df %>% arrange(desc(MeanDecreaseAccuracy))

# Top features from RF1
important_features <- importance_df$Feature[1:20]
print("Top features from RF1:")
print(important_features)


# Repeat RF fit 25 times with ntree = 10000 (Behnamian et al., 2017) to assess
#the stability of high ranking important variables

n_runs <- 25
set.seed(123)  

all_mda <- matrix(
  NA_real_,
  nrow = ncol(features_train),
  ncol = n_runs,
  dimnames = list(colnames(features_train), NULL)
)

for (i in seq_len(n_runs)) {
  rf_temp <- randomForest(
    x = features_train,
    y = labels_train,
    importance = TRUE,
    ntree = 10000
  )
  
  importance_matrix <- randomForest::importance(rf_temp)
  all_mda[, i] <- importance_matrix[
    rownames(all_mda),
    "MeanDecreaseAccuracy"
  ]
}

# Summarize importance and top frequency
top20_flags <- apply(all_mda, 2, function(x) rank(-x) <= 20)

stability_df <- data.frame(
  Feature = rownames(all_mda),
  Mean_MDA = rowMeans(all_mda, na.rm = TRUE),
  SD_MDA = apply(all_mda, 1, sd, na.rm = TRUE),
  Top20_Count = rowSums(top20_flags, na.rm = TRUE)
) %>%
  arrange(desc(Mean_MDA))

print(stability_df, row.names = FALSE, max = nrow(stability_df))
write.csv(
  stability_df,
  "stability_assessment_all_predictors.csv",
  row.names = FALSE
)

# Select predictors with the highest mean MDA and frequent inclusion in all 25 models
important_features <- head(stability_df$Feature, 20)
print(important_features)

# Create a reduced training predictors and retain label names
reduced_train <- training_df[, important_features, drop = FALSE]
labels_train <- as.factor(training_df$class)


# Select the 20 highest features by mean MDA and frequency
important_features <- head(stability_df$Feature, 20)
print(important_features)

# Create the reduced predictor dataset
reduced_train <- x_train[, important_features, drop = FALSE]
labels_train <- as.factor(training_df$class)


# --- Train Final RF Model --First set hyperparameters (mtry and node.size). assess with OOB
# and k repeated cross-validation

set.seed(123)
ctrl <- trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 3,
  classProbs = TRUE,
  summaryFunction = multiClassSummary
)

tune_grid <- expand.grid(
  mtry = c(2, 4, 6, 8, 10, 12, 14, 16, 20),     
  splitrule = "gini",                   
  min.node.size = c(1, 3, 6)            
)

# Train the Random Forest model with caret + ranger
rf_cv <- train(
  x = reduced_train,
  y = labels_train,
  method = "ranger",
  trControl = ctrl,                   
  tuneGrid = tune_grid,                 
  importance = "impurity",,
  num.trees = 500                       
)

rf_cv$results     
rf_cv$bestTune     
rf_cv$finalModel   
varImp(rf_cv)      

# Print the cross-validation results
print(as.data.frame(rf_cv$results), row.names = FALSE)

# Save them as a CSV file
write.csv(
  rf_cv$results,
  "rf_cv_results.csv",
  row.names = FALSE
)

plot(rf_cv)

best_model <- rf_cv$finalModel
oob_error <- rf_cv$finalModel$prediction.error


cat("Out-of-Bag Error Rate:", round(oob_error, 4), "\n")


# --- RF model Validation--- using independent validation dataset

validation_df <- validation %>% st_drop_geometry()

validation_reduced <- validation_df %>% 
  dplyr::select(all_of(important_features)) %>%
  mutate(across(everything(), ~ replace(., is.na(.), 0)))

labels_valid <- as.factor(validation_df$Class)
validation_pred <- predict(rf_cv, newdata = validation_reduced)

conf_mat_val <- confusionMatrix(validation_pred, labels_valid)
print(conf_mat_val)
conf_matrix <- as.data.frame.matrix(conf_mat_val$table)

validation$predicted_class <- validation_pred
st_write(validation, "validation_results_model.shp", delete_dsn = TRUE)
write.csv(conf_matrix, "confusion_matrix_validation.csv")

cm <- as.matrix(conf_mat_val$table)

# Safe division: returns NA if the denominator is zero
safe_divide <- function(numerator, denominator) {
  ifelse(denominator == 0, NA, numerator / denominator)
}

TP <- diag(cm)
FP <- rowSums(cm) - TP
FN <- colSums(cm) - TP
TN <- sum(cm) - TP - FP - FN

class_metrics <- data.frame(
  Class = rownames(cm),
  
  Sensitivity = safe_divide(TP, TP + FN),
  Specificity = safe_divide(TN, TN + FP),
  Precision = safe_divide(TP, TP + FP),
  Recall = safe_divide(TP, TP + FN),
  F1 = safe_divide(2 * TP, (2 * TP) + FP + FN),
  
  Producer_Accuracy = safe_divide(TP, TP + FN),
  User_Accuracy = safe_divide(TP, TP + FP),
  
  row.names = NULL
)

class_metrics

overall_accuracy <- conf_mat_val$overall["Accuracy"]
kappa <- conf_mat_val$overall["Kappa"]

overall_accuracy
kappa

write.csv(
  class_metrics,
  file = "class_metrics_validation.csv",
  row.names = FALSE
)


# --- Aply final RF model to cluster dataset (segmented objects)

shp_df <- cluster %>%
  st_drop_geometry() %>%
  dplyr::select(all_of(important_features)) %>%
  mutate(across(everything(), ~ replace(., is.na(.), 0)))

cluster$predicted_class <- predict(rf_cv, newdata = shp_df)

print("✅ Classification completed successfully.")
print(table(cluster$predicted_class))

cluster$fid <- as.integer(cluster$fid)

st_write(cluster, "file.name", layer = "layer_name", delete_dsn = TRUE)


# --- Accuracy Assessment -- assess classified cluster accuracy using 
# independent test dataset for each catchment area

# Drop geometry
acc_df <- test_data %>% st_drop_geometry()
pred_df <- st_drop_geometry(predicted)

# Inspect column names
colnames(acc_df)
colnames(pred_df)

# Merge by ID (adjust column name if needed)
merged_df <- acc_df %>%
  dplyr::select(DN, reference_class = Class) %>%
  inner_join(pred_df %>% dplyr::select(DN, predicted_class = predicted_class), by = "DN")


## Convert to factors and align levels ---

merged_df$reference_class <- as.factor(merged_df$reference_class)
merged_df$predicted_class <- as.factor(merged_df$predicted_class)

# Align factor levels
common_levels <- intersect(levels(merged_df$reference_class), levels(merged_df$predicted_class))
merged_df$reference_class <- factor(merged_df$reference_class, levels = common_levels)
merged_df$predicted_class <- factor(merged_df$predicted_class, levels = common_levels)


## --- 3. Compute confusion matrix and accuracy metrics --
conf_mat <- confusionMatrix(
  data = merged_df$predicted_class,
  reference = merged_df$reference_class
)

# --- Print summary to console ---
print(conf_mat)


# -Extract Results into Data Frames ---
# Confusion Matrix Table (counts)
conf_matrix_df <- as.data.frame(conf_mat$table)
colnames(conf_matrix_df) <- c("Reference_Class", "Predicted_Class", "Count")

# Overall Statistics (Accuracy, Kappa, etc.)
overall_stats_df <- as.data.frame(t(conf_mat$overall))
overall_stats_df <- tibble::rownames_to_column(overall_stats_df, "Metric")

# Class-wise Statistics (Sensitivity, Specificity, etc.)
byclass_df <- as.data.frame(conf_mat$byClass)
byclass_df <- tibble::rownames_to_column(byclass_df, "Class")
print(byclass_df)


# Create confusion matrix as table
cm_table <- conf_mat$table

# Producer’s Accuracy: diagonal / row sum
producer_acc <- diag(cm_table) / rowSums(cm_table)

# User’s Accuracy: diagonal / column sum
user_acc <- diag(cm_table) / colSums(cm_table)

# Combine into a tidy data frame
ua_pa_df <- data.frame(
  Class = names(producer_acc),
  Producer_Accuracy = round(producer_acc, 3),
  User_Accuracy = round(user_acc, 3)
)
conf_matrix_wide <- as.data.frame.matrix(conf_mat$table)

print(ua_pa_df)


## Export results as CSV 

write.csv(conf_matrix_df, "confusion_matrix.csv", row.names = FALSE)
write.csv(overall_stats_df, "overall_accuracy_metrics.csv", row.names = FALSE)
write.csv(byclass_df, "classwise_accuracy_metrics.csv", row.names = FALSE)
write.csv(ua_pa_df, "user_producer_accuracy.csv", row.names = FALSE)
write.csv(conf_matrix_wide, "confusion_matrix_matrixstyle.csv")
cat("\n✅ Export complete!\n")
cat("Files saved as:\n")
cat("- confusion_matrix.csv\n")
cat("- overall_accuracy_metrics.csv\n")
cat("- classwise_accuracy_metrics.csv\n")
cat("- user_producer_accuracy.csv\n")
