# 02_geostat_model.R
# Purpose: model-based geostatistics for P. falciparum prevalence (RDT) in
#          children aged 6 months-14 years, fitted separately for 2015 and 2020.
# Inputs:  data/processed/mis_clusters_harmonized.gpkg
#          data/processed/cov_stack_{year}_5km.tif, pop_0_14_{year}_5km.tif
# Outputs: outputs/rasters/pfpr_{mean,sd,lower,upper,exceed10}_{year}_5km.tif
#          outputs/tables/model_parameters.csv, model_validation.csv
#          outputs/figures/pfpr_2015_2020.png
# Usage:   Rscript R/02_geostat_model.R   (from the repository root)
#
# Model:   y_i ~ Binomial(m_i, p_i)
#          logit(p_i) = d_i' beta + S(x_i) + Z_i
#          S is a Gaussian process with exponential correlation (kappa = 0.5);
#          Z is independent cluster-level noise (nugget). Fitted by Monte Carlo
#          maximum likelihood.

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(ggplot2)
  library(PrevMap)
})
options(timeout = 600)
if (!file.exists("AGENT.md")) stop("Run this script from the repository root.")
set.seed(20150720)
dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# Elevation is left out: it is almost collinear with temperature (r = -0.96) and
# temperature acts directly on mosquito and parasite development. ITN use is
# left out because nets are targeted at high-transmission areas (reverse
# causality). Travel time is kept for the later prioritisation step.
covs <- c("temperature", "rainfall", "urbanization")
threshold <- 0.10  # exceedance: P(PfPR > 10%)
years <- c(2015, 2020)

clusters <- st_drop_geometry(
  st_read("data/processed/mis_clusters_harmonized.gpkg", quiet = TRUE))

# Coordinates are in kilometres (utm_*_km), which keeps the range parameter phi
# on a numerically stable scale.
mcmc <- control.mcmc.MCML(n.sim = 22000, burnin = 2000, thin = 10)

# PrevMap re-evaluates the model formula by name at prediction time, so it must
# be defined here at top level rather than inside fit_model().
form <- reformulate(covs, response = "y_pos")

fit_model <- function(data, par0, iterations) {
  # MCML is most accurate when the importance-sampling values (par0) are close
  # to the estimates, so each pass restarts from the previous solution.
  for (i in seq_len(iterations)) {
    fit <- binomial.logistic.MCML(
      formula = form, units.m = ~ m_tested, coords = ~ utm_x_km + utm_y_km, data = data,
      par0 = par0, control.mcmc = mcmc, kappa = 0.5,
      start.cov.pars = c(par0[["phi"]], par0[["tau2"]] / par0[["sigma2"]]),
      messages = FALSE, plot.correlogram = FALSE)
    est <- fit$estimate  # beta, then log sigma2, log phi, log tau2
    p <- length(covs) + 1
    par0 <- c(est[1:p], sigma2 = exp(est[[p + 1]]), phi = exp(est[[p + 2]]),
              tau2 = exp(est[[p + 3]]))
  }
  list(fit = fit, par = par0)
}

# Predict in blocks to limit memory. "marginal" predictions are pointwise, so
# blocking does not change what is estimated.
predict_points <- function(fit, newdata, block = 6000) {
  idx <- split(seq_len(nrow(newdata)), ceiling(seq_len(nrow(newdata)) / block))
  do.call(rbind, lapply(idx, function(i) {
    pr <- spatial.pred.binomial.MCML(
      fit, grid.pred = as.matrix(newdata[i, c("utm_x_km", "utm_y_km")]),
      predictors = newdata[i, covs, drop = FALSE], control.mcmc = mcmc,
      type = "marginal", scale.predictions = "prevalence",
      quantiles = c(0.025, 0.975), standard.errors = TRUE,
      thresholds = threshold, scale.thresholds = "prevalence",
      messages = FALSE)
    data.frame(mean = pr$prevalence$predictions,
               sd = pr$prevalence$standard.errors,
               lower = pr$prevalence$quantiles[, 1],
               upper = pr$prevalence$quantiles[, 2],
               exceed10 = as.numeric(pr$exceedance.prob))
  }))
}

parameters <- validation <- list()
maps <- list()

for (year in years) {
  message("== ", year)
  dat <- clusters[clusters$year == year, ]
  # Standardise with cluster means and SDs, and apply the same to the grid.
  centre <- colMeans(dat[covs])
  spread <- apply(dat[covs], 2, sd)
  dat[covs] <- scale(dat[covs], centre, spread)

  # Starting values from a non-spatial GLM.
  g <- glm(reformulate(covs, "cbind(y_pos, m_tested - y_pos)"), binomial, dat)
  start <- c(coef(g), sigma2 = 1.5, phi = 50, tau2 = 0.3)
  m <- fit_model(dat, start, iterations = 3)

  p <- length(covs) + 1
  est <- m$fit$estimate
  se <- sqrt(diag(m$fit$covariance))
  lo <- est - 1.96 * se
  hi <- est + 1.96 * se
  back <- function(v) c(v[1:p], exp(v[-(1:p)]))  # covariance terms were logged
  parameters[[as.character(year)]] <- data.frame(
    year = year,
    parameter = c("intercept", covs, "sigma2", "phi_km", "tau2"),
    estimate = back(est), lower95 = back(lo), upper95 = back(hi),
    row.names = NULL)

  # 5-fold cross-validation: how well are unsampled clusters predicted?
  fold <- sample(rep(1:5, length.out = nrow(dat)))
  held <- numeric(nrow(dat))
  for (k in 1:5) {
    mk <- fit_model(dat[fold != k, ], m$par, iterations = 1)
    held[fold == k] <- predict_points(mk$fit, dat[fold == k, ])$mean
  }
  obs <- dat$pfpr_obs
  validation[[as.character(year)]] <- data.frame(
    year = year, clusters = nrow(dat),
    mae = mean(abs(held - obs)), rmse = sqrt(mean((held - obs)^2)),
    correlation = cor(held, obs), bias = mean(held - obs),
    rmse_mean_only = sqrt(mean((obs - mean(obs))^2)))  # benchmark

  # Predict on every 5 km cell with complete covariates.
  stack <- rast(sprintf("data/processed/cov_stack_%d_5km.tif", year))[[covs]]
  grid <- as.data.frame(stack, xy = TRUE, cells = TRUE, na.rm = TRUE)
  grid$utm_x_km <- grid$x / 1000
  grid$utm_y_km <- grid$y / 1000
  grid[covs] <- scale(grid[covs], centre, spread)
  pred <- predict_points(m$fit, grid)

  layers <- lapply(names(pred), function(n) {
    r <- rast(stack, nlyrs = 1)
    values(r) <- NA
    r[grid$cell] <- pred[[n]]
    names(r) <- paste0("pfpr_", n, "_", year)
    writeRaster(r, sprintf("outputs/rasters/pfpr_%s_%d_5km.tif", n, year),
                overwrite = TRUE)
    r
  })

  pop <- rast(sprintf("data/processed/pop_0_14_%d_5km.tif", year))[grid$cell][, 1]
  cat(sprintf(paste("%d: %d cells predicted | population-weighted PfPR %.4f |",
                    "children in cells with P(PfPR>10%%) > 0.5: %.0f\n"),
              year, nrow(grid), sum(pred$mean * pop) / sum(pop),
              sum(pop[pred$exceed10 > 0.5])))
  maps[[as.character(year)]] <- data.frame(x = grid$x, y = grid$y,
                                           pfpr = pred$mean, year = year)
}

parameters <- do.call(rbind, parameters)
validation <- do.call(rbind, validation)
write.csv(parameters, "outputs/tables/model_parameters.csv", row.names = FALSE)
write.csv(validation, "outputs/tables/model_validation.csv", row.names = FALSE)
cat("\n"); print(parameters, digits = 3, row.names = FALSE)
cat("\n"); print(validation, digits = 3, row.names = FALSE)

# Map: the same classes for both years so that they can be compared.
labels <- c("under 1%", "1-5%", "5-10%", "10-20%", "20-40%", "over 40%")
map_df <- do.call(rbind, maps)
map_df$class <- cut(map_df$pfpr, c(-Inf, .01, .05, .1, .2, .4, Inf), labels)
utm <- "EPSG:32737"
boundary <- function(level) {
  f <- sprintf("data/raw/boundaries/gadm/gadm41_KEN_%d_pk.rds", level)
  st_as_sf(project(unwrap(readRDS(f)), utm))
}
fig <- ggplot() +
  geom_sf(data = boundary(0), fill = "#d9d8d4", colour = NA) +
  geom_raster(data = map_df, aes(x, y, fill = class)) +
  geom_sf(data = boundary(1), fill = NA, colour = "#52514e", linewidth = 0.12) +
  scale_fill_manual(
    values = setNames(c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced",
                        "#1b64be", "#0e3d7e"), labels),
    drop = FALSE, name = "PfPR") +
  facet_wrap(~ year) +
  coord_sf(crs = utm, datum = NA) +
  labs(title = "Predicted malaria parasite prevalence, ages 6 months to 14 years",
       subtitle = "Rapid diagnostic test, posterior mean, 5 km grid. Grey = no prediction.",
       caption = "Kenya Malaria Indicator Surveys 2015 and 2020.") +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", size = 12),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(10, 10, 10, 10))
ggsave("outputs/figures/pfpr_2015_2020.png", fig, width = 11, height = 6.5,
       dpi = 300)
