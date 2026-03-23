# Mandrills facial femininity preference — Code & Data

Code and data to reproduce the statistical analyses and figures of:

> **Dibot N. et al.**

---

## Repository structure

```
article_dibot_mandrills/
├── README.md
├── data/
│   ├── looking_time_pooled.csv                # Dataset 1 – pooled trials (138 trials)
│   └── looking_time_by_stimulus_type.csv      # Dataset 2 – split by stimulus type (276 trials)
├── 01_femininity_preference_models.R          # Femininity preference models (pooled data)
├── 02_animation_effect_models.R               # Femininity + animation effect models (split data)
└── outputs/                                   # Figures are saved here when scripts are run
```

## Data

| File | Rows | Description |
|------|------|-------------|
| `looking_time_pooled.csv` | 138 | Looking-time data for 22 male mandrills presented with pairs of female facial images varying in femininity. Each row = one trial. Separator: `;` |
| `looking_time_by_stimulus_type.csv` | 276 | Same paradigm with an additional manipulation: stimuli were either animated or static. Each row = one trial × stimulus type. Separator: `;` |

### Key variables

| Variable | Description |
|----------|-------------|
| `ID_ind` | Individual identity |
| `suc_ecr` / `ech_ecr` | Looking time (s) toward the less / more feminine image (Dataset 1) |
| `L_suc` / `L_ech` | Looking time (s) toward the less / more feminine image (Dataset 2) |
| `suc_w` | Femininity score of the less feminine image |
| `delta` | Between-image femininity difference |
| `animation` | Stimulus type: `anime` (animated) or `statique` (static) |
| `statut_animation` | Which stimulus type was presented first |
| `age_annee` | Age (years) |
| `rang_ind` | Dominance rank |
| `nb_test_ind` | Number of previous tests for the individual |
| `ecr_plus_fem` | Screen side displaying the more feminine image |
| `cage` | Capture cage |
| `img` | Stimulus image identity |
| `jour_test` | Test day |
| `Trial` | Trial identity |

## Analyses

### Script 01 — Femininity preference models (pooled data)

- **Input**: `data/looking_time_pooled.csv` (138 → 110 trials after exclusions)
- **Models**: Beta-GLMM (logit link) with relative looking-time weights
  - `mod_weighted` = article model (rank numeric)
  - `mod_weighted_rank_factor` = robustness check (rank as factor)
- **Output**: **Figure 2** — Marginal effect of femininity score (panel A) and between-image difference (panel B) on the proportion of looking time toward the less feminine image

### Script 02 — Femininity + animation effect models (split data)

- **Input**: `data/looking_time_by_stimulus_type.csv` (276 → 210 trials after exclusions)
- **Analysis 1** (proportion): Beta-GLMM
  - `mod_prop_rank_factor` = retained model (rank as factor, relative weights)
- **Analysis 2** (raw looking duration): Zero-inflated negative-binomial GLMM
  - `mod_zinb` = retained model
- **Outputs**:
  - **Figure 3** — Proportion toward less feminine image vs. femininity score (A) and delta (B)
  - **Figure 4** — Animation effect on looking duration (EMMs ± 95% CI from ZI-NB model)
  - **Supplementary Figures 1–3** — Distribution diagnostics (proportions histogram, raw times histogram, zero-inflation proportion)

## How to reproduce

1. **Requirements**: R ≥ 4.2 with the following packages:

   ```r
   install.packages(c("glmmTMB", "ggplot2", "ggeffects", "patchwork",
                       "gridExtra", "broom.mixed", "performance",
                       "dplyr", "forcats", "emmeans", "scales"))
   ```

2. **Set working directory** to this folder:

   ```r
   setwd("path/to/article_dibot_mandrills")
   ```

3. **Run the scripts in order**:

   ```r
   source("01_femininity_preference_models.R")
   source("02_animation_effect_models.R")
   ```

4. Figures are saved as PNG and PDF in the `outputs/` folder.

## License

Code is released under the [NCSA Open Source License](LICENSE). Data files are provided for reproducibility purposes accompanying the published article.
