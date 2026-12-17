# spatial regression with KNN weights, 2023
# input: MissForest-imputed panel 2020-2024

source("R/helpers.R")
suppressPackageStartupMessages({ library(spatialreg); library(lmtest); library(car) })

out_tab <- "output/tables"
out_fig <- "output/figures"

panel_file <- "data/food_security_panel_2020_2024_imputed.csv"
if (!file.exists(panel_file))
  stop("Imputed panel not found in data/.")

d <- read.csv(panel_file) |>
  filter(year == 2023) |>
  transmute(district, lon, lat,
            Food = y_food_security, Poverty = x1_poverty,
            SchoolBuild = x2_jhs_schools, MedicalPerson = x3_health_workers,
            Electricity = x4_no_electricity, Water = x5_clean_water) |>
  arrange(district)
stopifnot(nrow(d) == 42)
write.csv(d, "data/food_security_papua_island_2023.csv",
          row.names = FALSE)

vars <- c("Food", "Poverty", "SchoolBuild", "MedicalPerson", "Electricity",
          "Water")
xv <- vars[-1]
f <- reformulate(xv, "Food")

# descriptive statistics
say("1. Descriptive statistics")
desc <- d |> pivot_longer(all_of(vars), names_to = "variable") |>
  group_by(variable) |>
  summarise(min = min(value), q1 = quantile(value, .25),
            median = median(value), mean = mean(value),
            q3 = quantile(value, .75), max = max(value), .groups = "drop") |>
  mutate(variable = factor(variable, vars)) |> arrange(variable)
print(desc)
save_table(desc, file.path(out_tab, "T01_descriptive_statistics.csv"))

# KNN weights
W <- list(KNN2 = make_weights(d$lon, d$lat, "knn", k = 2),
          KNN3 = make_weights(d$lon, d$lat, "knn", k = 3))
for (nm in names(W)) cat(nm, ": connected sub-graphs =",
                         n.comp.nb(W[[nm]]$neighbours)$nc, "\n")

edges <- bind_rows(lapply(names(W), function(nm) {
  nb <- W[[nm]]$neighbours
  bind_rows(lapply(seq_along(nb), function(i)
    data.frame(weights = nm, x = d$lon[i], y = d$lat[i],
               xend = d$lon[nb[[i]]], yend = d$lat[nb[[i]]])))
}))
p <- ggplot() +
  geom_segment(data = edges, aes(x, y, xend = xend, yend = yend),
               colour = "#4C72B0", linewidth = .35) +
  geom_point(data = d, aes(lon, lat), colour = "#C44E52", size = 1.8) +
  facet_wrap(~weights) + coord_quickmap() +
  labs(title = "k-nearest-neighbour networks (k = 2 and k = 3)",
       x = NULL, y = NULL) + theme_paper()
save_plot(p, file.path(out_fig, "F01_knn_networks.png"), 10, 4.8)

# Moran's I for every variable
say("3. Global Moran's I")
mor <- bind_rows(lapply(names(W), function(nm)
  bind_rows(lapply(vars, function(v)
    cbind(weights = nm, moran_row(d[[v]], W[[nm]], v))))))
mor$pattern <- ifelse(mor$p_value < .05,
                      ifelse(mor$moran_I > 0, "Significant positive",
                             "Significant negative"), "Not significant")
print(mor[, c("weights", "variable", "moran_I", "p_value", "pattern")],
      row.names = FALSE)
save_table(mor, file.path(out_tab, "T02_moran_by_variable.csv"))

# OLS and diagnostics
say("4. OLS and diagnostics")
ols <- lm(f, data = d)
print(summary(ols))
new_rs <- exists("lm.RStests", where = asNamespace("spdep"), inherits = FALSE)
rs_test <- if (new_rs) spdep::lm.RStests else spdep::lm.LMtests
rs_names <- if (new_rs) c("RSerr", "RSlag", "adjRSerr", "adjRSlag") else
  c("LMerr", "LMlag", "RLMerr", "RLMlag")
diag_rows <- list(
  data.frame(test = "Normality (Shapiro-Wilk)",
             statistic = shapiro.test(residuals(ols))$statistic,
             p_value = shapiro.test(residuals(ols))$p.value),
  data.frame(test = "Heteroscedasticity (Breusch-Pagan)",
             statistic = bptest(ols)$statistic, p_value = bptest(ols)$p.value))
for (nm in names(W)) {
  mt <- lm.morantest(ols, W[[nm]])
  rs <- rs_test(ols, W[[nm]], test = rs_names)
  diag_rows[[length(diag_rows) + 1]] <- data.frame(
    test = c(paste0("Residual Moran's I (", nm, ")"),
             paste0(c("LM error", "LM lag", "Robust LM error",
                      "Robust LM lag"), " (", nm, ")")),
    statistic = c(mt$estimate[1], sapply(rs, function(r) r$statistic)),
    p_value = c(mt$p.value, sapply(rs, function(r) r$p.value)))
}
diag_tab <- bind_rows(diag_rows)
print(diag_tab, row.names = FALSE)
cat("VIF:\n"); print(round(vif(ols), 2))
save_table(diag_tab, file.path(out_tab, "T03_ols_diagnostics.csv"))
save_table(data.frame(variable = names(vif(ols)), vif = vif(ols)),
           file.path(out_tab, "T04_vif.csv"))

# six spatial models x two weights
say("5. SAR, SEM, SDM, SDEM, SAC, SLX")
fit_models <- function(lw) list(
  SAR  = lagsarlm(f, data = d, listw = lw),
  SEM  = errorsarlm(f, data = d, listw = lw),
  SDM  = lagsarlm(f, data = d, listw = lw, Durbin = TRUE),
  SDEM = errorsarlm(f, data = d, listw = lw, Durbin = TRUE),
  SAC  = sacsarlm(f, data = d, listw = lw),
  SLX  = lmSLX(f, data = d, listw = lw))
models <- lapply(W, fit_models)

cmp <- bind_rows(lapply(names(models), function(nm)
  bind_rows(lapply(names(models[[nm]]), function(m) {
    fit <- models[[nm]][[m]]
    ll <- logLik(fit)
    data.frame(weights = nm, model = m, AIC = AIC(fit), BIC = BIC(fit),
               logLik = as.numeric(ll), n_par = attr(ll, "df"))
  }))))
print(cmp, row.names = FALSE)
save_table(cmp, file.path(out_tab, "T05_model_comparison.csv"))
best_row <- cmp[which.min(cmp$AIC), ]
cat("Lowest AIC:", best_row$model, "with", best_row$weights, "\n")

p <- ggplot(cmp, aes(model, AIC, fill = weights)) +
  geom_col(position = "dodge", width = .7) +
  coord_cartesian(ylim = range(cmp$AIC) + c(-3, 3)) +
  labs(title = "AIC of the spatial regression models (lower is better)",
       x = NULL, fill = NULL) + theme_paper()
save_plot(p, file.path(out_fig, "F02_model_aic.png"), 8, 4.5)

# best model: SDEM with KNN-3
say("6. SDEM (KNN3): coefficients and impacts")
sdem <- models$KNN3$SDEM
print(summary(sdem))
# SDEM: direct = beta, indirect = theta
b <- coef(sdem); V <- vcov(sdem)
imp <- bind_rows(lapply(xv, function(v) {
  lv <- paste0("lag.", v)
  tot_se <- sqrt(V[v, v] + V[lv, lv] + 2 * V[v, lv])
  data.frame(variable = v,
             direct = b[v], indirect = b[lv], total = b[v] + b[lv],
             p_direct = 2 * pnorm(-abs(b[v] / sqrt(V[v, v]))),
             p_indirect = 2 * pnorm(-abs(b[lv] / sqrt(V[lv, lv]))),
             p_total = 2 * pnorm(-abs((b[v] + b[lv]) / tot_se)))
}))
print(imp, row.names = FALSE)
cat("lambda (spatial error) =", round(sdem$lambda, 4), "\n")
save_table(imp, file.path(out_tab, "T06_sdem_impacts.csv"))
save_table(data.frame(term = names(b), estimate = b,
                      se = sqrt(diag(V))[names(b)]),
           file.path(out_tab, "T07_sdem_coefficients.csv"))

p <- imp |> select(variable, direct, indirect, total) |>
  pivot_longer(-variable, names_to = "effect") |>
  mutate(effect = factor(effect, c("direct", "indirect", "total"))) |>
  ggplot(aes(value, variable, fill = effect)) +
  geom_col(position = "dodge") +
  geom_vline(xintercept = 0, colour = "grey40") +
  facet_wrap(~variable, scales = "free", ncol = 1) +
  labs(title = "SDEM (KNN-3): direct, indirect and total effects",
       x = "Effect on the Food Security Index", y = NULL, fill = NULL) +
  theme_paper() + theme(strip.text = element_blank())
save_plot(p, file.path(out_fig, "F03_sdem_impacts.png"), 8, 7)

cat("\nDone. Tables in", out_tab, "| figures in", out_fig, "\n")
