library(tidyverse)
library(tidymodels)

tidymodels_prefer()

df <- read_csv("data/input_bcell.csv", show_col_types = FALSE)

df_clean <- df %>%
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

set.seed(123)
split <- group_initial_split(df_clean, group = parent_protein_id, prop = 0.7)
train <- training(split)
test  <- testing(split)

set.seed(124)
cv_folds <- group_vfold_cv(train, group = parent_protein_id, v = 5)