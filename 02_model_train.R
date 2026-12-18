library(tidyverse)
library(tidymodels)

tidymodels_prefer()

train    <- readRDS("outputs/train_data.rds")
cv_folds <- readRDS("outputs/cv_folds.rds")

na_summary <- train %>%
  summarise(across(everything(), ~ mean(is.na(.x))))
cat("=== Training Missing Value Ratio ===\n")
print(na_summary)

num_df <- train %>%
  select(-target, -parent_protein_id, -protein_seq, -peptide_seq, -start_position, -end_position)

cor_mat <- cor(num_df, use = "pairwise.complete.obs")
cor_long <- as.data.frame(cor_mat) %>%
  rownames_to_column("Var1") %>%
  pivot_longer(-Var1, names_to = "Var2", values_to = "r")

p_cor <- ggplot(cor_long, aes(x = Var1, y = Var2, fill = r)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-1, 1)) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(title = "Feature Correlation Matrix (Training Set)", x = NULL, y = NULL, fill = "r")

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)
ggsave("outputs/figures/01_feature_correlation.png", p_cor, width = 8, height = 7, dpi = 300)

rec_scaled <- recipe(target ~ ., data = train) %>%
  step_rm(parent_protein_id, protein_seq, peptide_seq, start_position, end_position) %>%
  step_impute_median(all_numeric_predictors()) %>%
  step_normalize(all_numeric_predictors())

rec_raw <- recipe(target ~ ., data = train) %>%
  step_rm(parent_protein_id, protein_seq, peptide_seq, start_position, end_position) %>%
  step_impute_median(all_numeric_predictors())

log_spec <- logistic_reg() %>%
  set_engine("glm") %>%
  set_mode("classification")

rf_spec <- rand_forest(trees = 300, min_n = 10) %>%
  set_engine("ranger", importance = "impurity", num.threads = max(1, parallel::detectCores() - 1)) %>%
  set_mode("classification")

xgb_base_spec <- boost_tree(
  trees = 300,
  tree_depth = 6,
  learn_rate = 0.05,
  min_n = 10,
  loss_reduction = 0.1
) %>%
  set_engine("xgboost", nthread = max(1, parallel::detectCores() - 1)) %>%
  set_mode("classification")

xgb_tune_spec <- boost_tree(
  trees = 300,
  tree_depth = tune(),
  learn_rate = tune(),
  min_n = tune(),
  loss_reduction = 0.1
) %>%
  set_engine("xgboost", nthread = max(1, parallel::detectCores() - 1)) %>%
  set_mode("classification")

wf_set <- workflow_set(
  preproc = list(
    scaled = rec_scaled,
    raw    = rec_raw,
    raw    = rec_raw,
    raw    = rec_raw
  ),
  models = list(
    logistic = log_spec,
    rf       = rf_spec,
    xgb_base = xgb_base_spec,
    xgb_tune = xgb_tune_spec
  ),
  cross = FALSE
)

eval_metrics <- metric_set(pr_auc, roc_auc, accuracy)

fixed_ids <- c("scaled_logistic", "raw_rf", "raw_xgb_base")
wf_fixed  <- wf_set[wf_set$wflow_id %in% fixed_ids, ]
wf_tune   <- wf_set[!wf_set$wflow_id %in% fixed_ids, ]

set.seed(123)
cv_fixed <- wf_fixed %>%
  workflow_map(
    fn        = "fit_resamples",
    resamples = cv_folds,
    metrics   = eval_metrics,
    control   = control_resamples(save_pred = TRUE, verbose = TRUE)
  )

set.seed(123)
cv_tuned <- wf_tune %>%
  workflow_map(
    fn        = "tune_grid",
    resamples = cv_folds,
    grid      = 6,
    metrics   = eval_metrics,
    control   = control_grid(save_pred = TRUE, verbose = TRUE)
  )

cv_results <- bind_rows(cv_fixed, cv_tuned)

cv_summary <- rank_results(cv_results, rank_metric = "pr_auc", select_best = TRUE)
cat("=== 5-Fold Group CV Results (Ranked by PR-AUC) ===\n")
print(cv_summary %>% select(wflow_id, .metric, mean, std_err, rank))

saveRDS(cv_results, "outputs/cv_results.rds")
saveRDS(cv_summary, "outputs/cv_summary.rds")