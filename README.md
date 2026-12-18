# BIO215-Group24-Ruotong-Wang-ML

Machine learning training, evaluation, and TreeSHAP interpretation scripts along with exported model artifacts for linear B-cell epitope prediction (BIO215 Capstone Project, Group 24).

## Repository Contents

All scripts and exported model files are stored in the repository root:

- `01_data_clean.R` — Data cleaning, protein-level grouping, and feature engineering script.
- `02_model_train.R` — Model training, 5-fold group cross-validation, and hyperparameter tuning script.
- `03_eval_shap.R` — Performance evaluation, visualization, and TreeSHAP interpretation script.
- `final_xgb_model.rds` — Exported final tuned XGBoost model (`raw_xgb_tune`).
- `model_feature_names.rds` — Feature names expected by the trained model.
- `raw_input_columns.rds` — Raw input column schema.
- `toy_covid_sample.csv` — Example input dataset for testing predictions.

## Model Comparison (5-Fold Group CV)

Models were ranked by AUPRC (`pr_auc`) under 5-fold protein-grouped cross-validation (mean ± SE):

| Model (`wflow_id`) | Accuracy | AUPRC (`pr_auc`) | AUROC (`roc_auc`) | Rank |
| :--- | :---: | :---: | :---: | :---: |
| `raw_xgb_tune` (selected) | 0.606 ± 0.054 | 0.439 ± 0.063 | 0.642 ± 0.044 | 1 |
| `raw_xgb_base` | 0.568 ± 0.029 | 0.399 ± 0.045 | 0.624 ± 0.015 | 2 |
| `raw_rf` | 0.373 ± 0.046 | 0.361 ± 0.051 | 0.597 ± 0.029 | 3 |
| `scaled_logistic` | 0.731 ± 0.039 | 0.330 ± 0.052 | 0.572 ± 0.034 | 4 |

Full held-out test results, SARS external validation, feature importance, and TreeSHAP analyses are presented in the submitted PDF report.

## How to Reproduce

1. Download the raw CSV datasets (`input_bcell.csv`, `input_sars.csv`, `input_covid.csv`) from Kaggle: REPLACE_WITH_KAGGLE_DATASET_URL
2. Adjust local input/output directory paths inside the scripts if needed (this repository stores scripts and exported files flat at the root).
3. Run `01_data_clean.R` → `02_model_train.R` → `03_eval_shap.R` sequentially in R (`v4.5.0`) with the packages listed in the report.

## Related Project Links

- **R Package (`LinearBCE`):** https://github.com/Addict263/LinearBCE
- **Shiny Web App:** https://jiayuliu24.shinyapps.io/bio215-epitope-shiny/
