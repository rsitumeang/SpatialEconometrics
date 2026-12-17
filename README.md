# Spatial regression with KNN weights for food conditions in Papua (2023)

**Author:** Radian Januari Situmeang, Department of Statistics, Universitas Cenderawasih, Jayapura, Indonesia · [Google Scholar](https://scholar.google.com/citations?hl=en&user=RFzm3UQAAAAJ)

**Manuscript.** *Application of spatial regression models with k-nearest
neighbors (KNN) spatial weighting to analyze food conditions in Papua.*

## Question

In a single year (2023), do the food conditions of a district depend on its
neighbours, and through which channel? The six classic specifications make
different assumptions:

| Model | Spatial term |
|---|---|
| SAR | lag of Y (ρWy) |
| SEM | lag of the error (λWu) |
| SLX | lags of the X variables (WXθ) |
| SDM | ρWy + WXθ |
| SDEM | WXθ + λWu |
| SAC | ρWy + λWu |

## Data

42 districts of Papua Island, 2023. The input is the MissForest-imputed
panel `data/food_security_panel_2020_2024_imputed.csv`, produced in the
companion repository *imputation-spatial-panel-food-security-papua*. Health
workers are missing for every district in 2023 in the raw data, so imputed
values are needed. The 2023 cross-section used in the models is saved as
`data/food_security_papua_island_2023.csv`.

| Name | Variable |
|---|---|
| Food | Food Security Index |
| Poverty | Poverty rate (%) |
| SchoolBuild | Junior high school buildings |
| MedicalPerson | Health workers (imputed) |
| Electricity | Households without PLN electricity (%) |
| Water | Households with clean water (%) |

## Pipeline (`R/01_spatial_regression_2023.R`)

1. Descriptive statistics (quartiles).
2. KNN weights with k = 2 and k = 3 (k = 2 leaves 5 separate sub-networks;
   k = 3 connects all districts).
3. Global Moran's I of every variable for both weights.
4. OLS with Shapiro–Wilk, VIF, Breusch–Pagan, residual Moran's I and LM tests.
5. SAR, SEM, SDM, SDEM, SAC, SLX for both weights (`spatialreg`); AIC, BIC,
   log-likelihood.
6. SDEM with KNN-3 (the manuscript's final model): direct (β), indirect (θ)
   and total (β + θ) effects with delta-method p-values.

## Results: manuscript vs re-run

| | Manuscript | Re-run |
|---|---|---|
| Quartiles of Poverty, SchoolBuild, Electricity, Water, Food | Table 4.1 | **identical** (the manuscript's table swaps the Food and Poverty labels) |
| Quartiles of MedicalPerson | 138 / 229 / 404 / 538 / 743 / 1628 | 141 / 255 / 423 / 551 / 633 / 1686 |
| Moran's I, Food (KNN-3) | positive, p = 0.009 | 0.29, p = 0.002 |
| Residual Moran's I of OLS | not significant | not significant |
| Lowest AIC | SDEM, KNN-3 (330.34) | SAR, KNN-3 (326.20); SDEM 332.06 |
| SDEM direct effect of poverty | −1.377*** | −1.098*** |
| SDEM spillover of medical personnel | 0.053*** | 0.008 (n.s.) |

The descriptive results and the strong negative direct effect of poverty are
reproduced. The spillover results are not: they rest on the 2023 health-worker
values, which are fully imputed, and a new MissForest run gives different
values from the ones used in the manuscript. Running the models on the
manuscript's own imputed file would settle this.

## How to run

Open the `.Rproj` file in RStudio (so the working directory is the repository
root), or use a terminal in the repository root:

```bash
Rscript R/install_packages.R   # once
Rscript run_all.R              # full analysis
```

Tables are written to `output/tables/` and figures to `output/figures/`.
They are already included, so the results can be read without running
anything. Random steps use fixed seeds, so every run gives the same numbers.
Tested with R 4.3.3; package versions are in `sessionInfo.txt`.

## Repository structure

```
R/
  01_spatial_regression_2023.R   full analysis
  helpers.R                      shared functions
data/
  food_security_panel_2020_2024_imputed.csv   input (MissForest-imputed panel)
  food_security_papua_island_2023.csv         2023 cross-section used in the models
output/tables, output/figures
```

## Related repositories

* *gwpr-poverty-papua*: GWPR of poverty in Papua Province, 2017–2022
* *mgwr-food-security-papua*: GWR and MGWR of food security in Papua Province, 2023
* *mgwr-poverty-indonesia*: GWR and MGWR of poverty in Indonesia's 38 provinces, 2024
* *imputation-spatial-panel-food-security-papua*: Imputation (MICE, KNN, MissForest) and spatial panel models of food security, Papua Island 2020–2024

## License

Code: MIT (see `LICENSE`). Data: public statistics from BPS (Statistics
Indonesia) and Badan Pangan Nasional; please cite the original sources.
