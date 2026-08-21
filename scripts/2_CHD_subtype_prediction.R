# =============================================================================
# CHD subtype prediction from HPO terms with a GBRT model
# =============================================================================

library(xgboost);

# --- Input data --------------------------------------------------------------
# model_matrix: binary matrix, rows are research probands with HPO phenotype and
#               manually reviewed CHD subtype, columns are the augmented HPO
#               terms under HP:0001626, 1 = present, 0 = absent
# model_label:  data frame with Sample_ID and Label, Label is the manually
#               reviewed CHD subtype coded as 0 to 8 (ASD, AVC, CTD, D-TGA,
#               TOF, LVO, HLHS, HTX, Other)

set.seed(123);
num_class <- length(unique(model_label$Label));

# Split into training / validation (80%) and test (20%) sets
train_ID <- sample(rownames(model_matrix), round(nrow(model_matrix) * 0.8));
test_ID  <- setdiff(rownames(model_matrix), train_ID);

train_data <- xgb.DMatrix(data = model_matrix[train_ID, ], label = model_label[train_ID, "Label"]);
test_data  <- xgb.DMatrix(data = model_matrix[test_ID, ],  label = model_label[test_ID, "Label"]);
model_data <- xgb.DMatrix(data = model_matrix, label = model_label$Label);

# --- Grid search for eta, gamma and max_depth --------------------------------
# Five-fold cross-validation, the multiclass log-loss (mlogloss) is minimized
eta_list       <- seq(0.10, 0.30, 0.01);
gamma_list     <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5);
max_depth_list <- c(1:20);

best_mlogloss <- Inf;
best_params   <- list();
for (eta in eta_list) {
    for (gamma in gamma_list) {
        for (max_depth in max_depth_list) {
            cv_result <- xgb.cv(
                params = list(eta = eta, gamma = gamma, max_depth = max_depth,
                              objective = "multi:softprob", num_class = num_class,
                              eval_metric = "mlogloss"),
                data = train_data, nrounds = 200, nfold = 5, verbose = 0
            );
            min_mlogloss <- min(cv_result$evaluation_log$test_mlogloss_mean);
            if (min_mlogloss < best_mlogloss) {
                best_mlogloss <- min_mlogloss;
                best_params <- list(eta = eta, gamma = gamma, max_depth = max_depth);
            }
            message(sprintf("eta %.2f, gamma %.1f, max_depth %2d, mlogloss %.6f",
                            eta, gamma, max_depth, min_mlogloss));
        }
    }
}

model_params <- list(eta = best_params$eta, gamma = best_params$gamma,
                     max_depth = best_params$max_depth, objective = "multi:softprob",
                     num_class = num_class, eval_metric = "mlogloss");

# --- Optimal number of boosting iterations -----------------------------------
cv_result    <- xgb.cv(params = model_params, data = train_data, nrounds = 1000,
                       nfold = 5, early_stopping_rounds = 50, verbose = 0);
best_nrounds <- cv_result$best_iteration;

# --- Evaluate on the test set ------------------------------------------------
train_model <- xgboost(data = train_data, params = model_params, nrounds = best_nrounds, verbose = 0);
test_prob   <- matrix(predict(train_model, test_data), ncol = num_class, byrow = TRUE);
test_pred   <- apply(test_prob, 1, which.max) - 1;
confusion_matrix <- table(Predicted = test_pred, Observed = model_label[test_ID, "Label"]);

# --- Final model and prediction in the clinical cohort -----------------------
# clinical_matrix has the same columns as model_matrix
GBRT_model <- xgboost(data = model_data, params = model_params, nrounds = best_nrounds, verbose = 0);

predict_prob <- matrix(predict(GBRT_model, xgb.DMatrix(data = clinical_matrix)), ncol = num_class, byrow = TRUE);
rownames(predict_prob) <- rownames(clinical_matrix);

# Predicted subtype is the class with the highest probability; prediction
# confidence is the difference between the best and the second best class
predict_result <- data.frame(
    Sample_ID  = rownames(clinical_matrix),
    Label      = apply(predict_prob, 1, which.max) - 1,
    Prob       = apply(predict_prob, 1, max),
    Confidence = apply(predict_prob, 1, function(x) { diff(sort(x, decreasing = TRUE)[c(2, 1)]); }),
    stringsAsFactors = FALSE
);

feature_importance <- xgb.importance(model = GBRT_model);

# --- Output ------------------------------------------------------------------
# predict_result:     one row per clinical proband, predicted subtype (Label),
#                     its probability and the margin over the second best class
# confusion_matrix:   predicted vs. manually reviewed subtype in the test set,
#                     used to derive the balanced accuracy of each subtype
# feature_importance: HPO terms ranked by Gain, with Cover and Frequency
