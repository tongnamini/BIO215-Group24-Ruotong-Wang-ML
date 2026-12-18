# BIO215-Group24-Ruotong-Wang-ML
# BIO215 Group 24 — ML Modeling Code & Outputs

Machine learning training, evaluation, and TreeSHAP interpretation scripts for linear B-cell epitope prediction (BIO215 Capstone Project, Group 24).

## Repository Structure

- `scripts/` — Modeling pipeline scripts (run in order: `01_data_clean.R` → `02_model_train.R` → `03_eval_shap.R`).
- `outputs/` — Saved evaluation summaries, metrics, and generated figures (e.g., `cv_results.rds`, `cv_summary.rds`).

## Final Model Summary (5-Fold Group CV)

- **Selected model:** `raw_xgb_tune` (XGBoost)
- **Accuracy:** `0.606`
- **AUPRC (`pr_auc`):** `0.439`
- **AUROC (`roc_auc`):** `0.642`

Full evaluation tables, external validation results, and TreeSHAP interpretations are provided in the submitted PDF report.

## How to Reproduce

1. Download the raw CSV datasets (`input_bcell.csv`, `input_sars.csv`, `input_covid.csv`) from the Kaggle dataset page: https://www.kaggle.com/datasets/futurecorporation/epitope-prediction 
2. Run the scripts in `scripts/` sequentially (`01` → `02` → `03`) in R (`v4.5.0`) with the required packages listed in the report.

## Related Project Links

- **R Package (`LinearBCE`):** https://github.com/Addict263/LinearBCE
- **Shiny Web App:** https://jiayuliu24.shinyapps.io/bio215-epitope-shiny/
