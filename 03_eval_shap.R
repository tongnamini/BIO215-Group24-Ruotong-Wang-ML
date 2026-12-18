library(tidyverse)
library(tidymodels)
library(patchwork)

tidymodels_prefer()

train      <- readRDS("outputs/train_data.rds")
test       <- readRDS("outputs/test_data.rds")
cv_results <- readRDS("outputs/cv_results.rds")
cv_summary <- readRDS("outputs/cv_summary.rds")

best_xgb_id <- cv_summary %>%
  filter(.metric == "pr_auc", str_detect(wflow_id, "xgb")) %>%
  slice_max(mean, n = 1, with_ties = FALSE) %>%
  pull(wflow_id)

cat("Selected best XGBoost workflow:", best_xgb_id, "\n")

best_res    <- extract_workflow_set_result(cv_results, id = best_xgb_id)
best_params <- select_best(best_res, metric = "pr_auc")
print(best_params)

best_wf  <- extract_workflow(cv_results, id = best_xgb_id) %>%
  finalize_workflow(best_params)
final_wf <- fit(best_wf, data = train)

test_preds   <- augment(final_wf, new_data = test)
test_roc_auc <- roc_auc(test_preds, truth = target, .pred_1, event_level = "first")
test_pr_auc  <- pr_auc(test_preds,  truth = target, .pred_1, event_level = "first")
test_acc     <- accuracy(test_preds, truth = target, .pred_class)

cat("=== Independent Test Set Performance ===\n")
print(bind_rows(test_roc_auc, test_pr_auc, test_acc))

roc_df <- roc_curve(test_preds, truth = target, .pred_1, event_level = "first")
pr_df  <- pr_curve(test_preds,  truth = target, .pred_1, event_level = "first")

p_roc <- autoplot(roc_df) +
  labs(
    title = paste0("ROC Curve (AUROC = ", round(test_roc_auc$.estimate, 3), ")"),
    x = "1 - Specificity (FPR)",
    y = "Sensitivity (TPR)"
  ) +
  theme_bw(base_size = 12)

p_pr <- autoplot(pr_df) +
  labs(
    title = paste0("Precision-Recall Curve (AUPRC = ", round(test_pr_auc$.estimate, 3), ")"),
    x = "Recall",
    y = "Precision"
  ) +
  theme_bw(base_size = 12)

ggsave("outputs/figures/02_roc_pr_curves.png", p_roc + p_pr, width = 11, height = 5, dpi = 300)

xgb_fit_obj <- extract_fit_engine(final_wf)
imp_tbl <- xgboost::xgb.importance(model = xgb_fit_obj) %>%
  as_tibble() %>%
  slice_max(Gain, n = 11) %>%
  mutate(Feature = fct_reorder(Feature, Gain))

p_imp <- ggplot(imp_tbl, aes(x = Gain, y = Feature)) +
  geom_col(fill = "#2B6CB0", width = 0.7) +
  theme_bw(base_size = 12) +
  labs(title = "XGBoost Feature Importance (Gain)", x = "Gain", y = NULL)

ggsave("outputs/figures/03_feature_importance.png", p_imp, width = 8, height = 5.5, dpi = 300)

X_test_proc <- bake(extract_recipe(final_wf, estimated = TRUE), new_data = test) %>%
  select(-target) %>%
  as.data.frame()

set.seed(123)
idx_sample <- sample(seq_len(nrow(X_test_proc)), size = min(500, nrow(X_test_proc)))
X_sub <- X_test_proc[idx_sample, , drop = FALSE]

dmat_sub    <- xgboost::xgb.DMatrix(data = as.matrix(X_sub), feature_names = colnames(X_sub))
contrib_mat <- predict(xgb_fit_obj, newdata = dmat_sub, predcontrib = TRUE)

n_feat   <- ncol(X_sub)
shap_mat <- contrib_mat[, seq_len(n_feat), drop = FALSE]
colnames(shap_mat) <- colnames(X_sub)

shap_long <- as_tibble(shap_mat) %>%
  mutate(.id = seq_len(nrow(shap_mat))) %>%
  pivot_longer(-.id, names_to = "Feature", values_to = "SHAP")

x_scaled_long <- as_tibble(X_sub) %>%
  mutate(across(everything(), ~ percent_rank(.x))) %>%
  mutate(.id = seq_len(nrow(X_sub))) %>%
  pivot_longer(-.id, names_to = "Feature", values_to = "Feature_Pct")

shap_df <- left_join(shap_long, x_scaled_long, by = c(".id", "Feature"))

feat_order <- shap_df %>%
  group_by(Feature) %>%
  summarise(mean_abs_shap = mean(abs(SHAP), na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_abs_shap) %>%
  pull(Feature)

shap_df <- shap_df %>%
  mutate(Feature = factor(Feature, levels = feat_order))

set.seed(123)
p_shap_beeswarm <- ggplot(shap_df, aes(x = SHAP, y = Feature, color = Feature_Pct)) +
  geom_point(position = position_jitter(height = 0.2, width = 0), size = 1.2, alpha = 0.75) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0.5,
    breaks = c(0, 0.5, 1), labels = c("Low", "Mid", "High")
  ) +
  theme_bw(base_size = 11) +
  labs(
    title = "TreeSHAP Summary Plot (Test Sample)",
    x = "SHAP Value (Impact on Log-Odds)",
    y = NULL,
    color = "Feature Value\n(Raw Quantile)"
  )

shap_bar_df <- shap_df %>%
  group_by(Feature) %>%
  summarise(mean_abs_shap = mean(abs(SHAP), na.rm = TRUE), .groups = "drop")

p_shap_bar <- ggplot(shap_bar_df, aes(x = mean_abs_shap, y = Feature)) +
  geom_col(fill = "#2B6CB0", width = 0.7) +
  theme_bw(base_size = 11) +
  labs(title = "Mean |SHAP| Value", x = "Mean |SHAP| Value", y = NULL)

ggsave("outputs/figures/04_shap_beeswarm.png", p_shap_beeswarm, width = 8.5, height = 5.5, dpi = 300)
ggsave("outputs/figures/05_shap_bar.png", p_shap_bar, width = 7.5, height = 5.5, dpi = 300)

sars_path <- "data/input_sars.csv"
if (file.exists(sars_path)) {
  sars_raw <- read_csv(sars_path, show_col_types = FALSE) %>%
    mutate(
      peptide_length = end_position - start_position + 1,
      protein_length = nchar(protein_seq),
      rel_start = if_else(
        protein_length > 0,
        pmin(pmax(start_position / protein_length, 0), 1),
        NA_real_
      ),
      target = factor(target, levels = c("1", "0"))
    )
  sars_preds <- augment(final_wf, new_data = sars_raw)
  sars_roc   <- roc_auc(sars_preds, truth = target, .pred_1, event_level = "first")
  sars_pr    <- pr_auc(sars_preds,  truth = target, .pred_1, event_level = "first")
  cat("=== External Validation on SARS (data/input_sars.csv) ===\n")
  print(bind_rows(sars_roc, sars_pr))
} else {
  warning("未找到 data/input_sars.csv，跳过 SARS 外部验证。")
}

feature_names    <- colnames(X_test_proc)
raw_feature_cols <- setdiff(names(train), "target")

saveRDS(final_wf, "outputs/final_xgb_model.rds")
saveRDS(feature_names, "outputs/model_feature_names.rds")
saveRDS(raw_feature_cols, "outputs/raw_input_columns.rds")

covid_path <- "data/input_covid.csv"
if (file.exists(covid_path)) {
  covid_sample <- read_csv(covid_path, show_col_types = FALSE) %>%
    mutate(
      peptide_length = end_position - start_position + 1,
      protein_length = nchar(protein_seq),
      rel_start = if_else(
        protein_length > 0,
        pmin(pmax(start_position / protein_length, 0), 1),
        NA_real_
      )
    ) %>%
    slice_head(n = 10)
  write_csv(covid_sample, "outputs/toy_covid_sample.csv")
} else {
  warning("未找到 data/input_covid.csv，跳过示例数据导出。")
}

cat("全部完成！交付物已生成于 outputs/ 目录。\n")