# 01_data_prep.R
# Purpose: harmonise the 2015 and 2020 Kenya MIS clusters and align all
#          covariates to one 5 km grid in EPSG:32737.
# Inputs:  data/raw/mis/       KEPR7A/KEPR81 person recodes, KEGE7A/KEGE81 GPS
#          data/raw/{boundaries,rasters,worldpop}/  (from 00_download_open_data.R)
# Outputs: data/processed/mis_clusters_harmonized.gpkg
#          data/processed/cov_stack_{2015,2020}_5km.tif
#          data/processed/pop_0_14_{2015,2020}_5km.tif
# Usage:   Rscript R/01_data_prep.R   (from the repository root)

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(sf)
  library(terra)
  library(exactextractr)
})
options(timeout = 600)
if (!file.exists("AGENT.md")) stop("Run this script from the repository root.")

crs_utm <- "EPSG:32737"
cell_m  <- 5000
dir_out <- "data/processed"
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

surveys <- list(
  "2015" = list(pr = "data/raw/mis/KEPR7ADT/KEPR7AFL.DTA",
                ge = "data/raw/mis/KEGE7AFL/KEGE7AFL.shp"),
  "2020" = list(pr = "data/raw/mis/KEPR81DT/KEPR81FL.DTA",
                ge = "data/raw/mis/KEGE81FL/KEGE81FL.shp")
)
years <- names(surveys)

# 1. Cluster-level RDT prevalence ---------------------------------------------
pr_vars <- c("hv001", "hv005", "hv006", "hv007", "hv025", "hv103", "hv105",
             "hml16", "hml16a", "hc1", "hml32", "hml35")

read_clusters <- function(year) {
  # Value labels are dropped so that codes compare as plain numbers.
  pr <- read_dta(surveys[[year]]$pr, col_select = all_of(pr_vars)) |>
    zap_labels() |> zap_label() |> zap_formats() |>
    mutate(across(everything(), as.numeric))
  stopifnot(all(pr$hv007 == as.numeric(year)))

  pr |>
    mutate(
      # hml16 is the corrected age in years; 95 and above are special codes.
      age_y = coalesce(ifelse(hml16 < 95, hml16, NA),
                       ifelse(hv105 < 95, hv105, NA)),
      # Age in months: code 60 means "60 or older".
      age_m = coalesce(hc1, hml16a)
    ) |>
    # De facto residents only: they slept there, so exposure matches location.
    # RDT (hml35) is used rather than microscopy (hml32); ITN use is left out
    # of the dataset's covariates to avoid reverse causality.
    filter(hv103 == 1,
           age_y <= 14,
           age_y >= 1 | (!is.na(age_m) & age_m >= 6),
           hml35 %in% c(0, 1)) |>
    group_by(hv001) |>
    summarise(m_tested = n(),
              y_pos    = sum(hml35),
              pfpr_obs = y_pos / m_tested,   # unweighted, for the binomial model
              mean_wt  = mean(hv005) / 1e6,  # DHS weights carry 6 decimals
              hv006    = min(hv006),
              hv025    = first(hv025),
              .groups  = "drop") |>
    mutate(year = as.integer(year))
}

join_gps <- function(year) {
  clusters <- read_clusters(year)
  gps <- st_read(surveys[[year]]$ge, quiet = TRUE) |>
    st_drop_geometry() |>
    select(DHSCLUST, URBAN_RURA, LATNUM, LONGNUM)
  joined <- inner_join(clusters, gps, by = c("hv001" = "DHSCLUST"))
  # DHS codes a missing GPS fix as (0, 0).
  kept <- filter(joined, !is.na(LATNUM), !is.na(LONGNUM),
                 !(LATNUM == 0 & LONGNUM == 0))
  message(sprintf("%s: %d clusters with RDT, %d unmatched to GPS, %d bad GPS",
                  year, nrow(clusters), nrow(clusters) - nrow(joined),
                  nrow(joined) - nrow(kept)))
  st_as_sf(kept, coords = c("LONGNUM", "LATNUM"), crs = 4326) |>
    st_transform(crs_utm)
}
clusters <- setNames(lapply(years, join_gps), years)

# 2. Master 5 km grid ---------------------------------------------------------
adm0 <- readRDS("data/raw/boundaries/gadm/gadm41_KEN_0_pk.rds") |>
  unwrap() |> project(crs_utm)

# Snap the extent to multiples of 5 km so every layer shares the same origin.
e <- ext(adm0)
template <- rast(
  xmin = floor(xmin(e) / cell_m) * cell_m, xmax = ceiling(xmax(e) / cell_m) * cell_m,
  ymin = floor(ymin(e) / cell_m) * cell_m, ymax = ceiling(ymax(e) / cell_m) * cell_m,
  resolution = cell_m, crs = crs_utm
)
# touches = TRUE keeps coastal and border cells, where people and clusters are.
inside <- rasterize(adm0, template, field = 1, touches = TRUE)

# 3. Population aged 0-14 -----------------------------------------------------
pop_0_14 <- function(year) {
  files <- sprintf("ken_%s_%s_%s_CN_100m_R2025A_v1.tif",
                   rep(c("f", "m"), 4), rep(c("00", "01", "05", "10"), each = 2),
                   year)
  paths <- vapply(files, function(f) {
    p <- file.path(c("data/raw/rasters", "data/raw/worldpop"), f)
    p <- p[file.exists(p)]
    if (!length(p)) stop("missing WorldPop file: ", f)
    p[1]
  }, character(1))

  # Cells with no settlement are NA in the constrained product: they are zero.
  total <- sum(rast(paths), na.rm = TRUE)
  km1 <- aggregate(total, fact = 10, fun = "sum", na.rm = TRUE)

  # Move counts, not a resampled surface: each ~1 km cell is assigned whole to
  # the 5 km cell containing its centre, so the national total is preserved.
  pts <- project(as.points(km1, na.rm = TRUE), crs_utm)
  out <- rasterize(pts, template, field = names(km1), fun = "sum",
                   background = 0)
  out <- mask(out, inside)
  names(out) <- paste0("pop_0_14_", year)

  src <- global(km1, "sum", na.rm = TRUE)[1, 1]
  kept <- global(out, "sum", na.rm = TRUE)[1, 1]
  message(sprintf("%s population 0-14: source %.0f, 5 km grid %.0f (%.3f%% diff)",
                  year, src, kept, 100 * (kept - src) / src))
  writeRaster(out, file.path(dir_out, sprintf("pop_0_14_%s_5km.tif", year)),
              overwrite = TRUE)
  out
}
pop <- setNames(lapply(years, pop_0_14), years)

# 4. Covariate stacks ---------------------------------------------------------
# Elevation and temperature are ~1 km, so they are area-averaged to 5 km.
# CHIRPS is already ~5 km, so it is interpolated.
to_grid <- function(x, method) mask(project(x, template, method = method), inside)

elevation <- to_grid(rast("data/raw/rasters/elevation/KEN_elv_msk.tif"), "average")
tavg <- rast("data/raw/rasters/climate/wc2.1_country/KEN_wc2.1_30s_tavg.tif")
stopifnot(nlyr(tavg) == 12)
temperature <- to_grid(mean(tavg), "average")  # long-term baseline, both years

stacks <- setNames(lapply(years, function(year) {
  rain <- to_grid(rast(sprintf("data/raw/rasters/chirps_%s.tif", year)),
                  "bilinear")
  # Urbanisation proxy: log density of residents aged 0-14 per km2. The log
  # tames the extreme skew between Nairobi and the arid north.
  urban <- log1p(pop[[year]] / (cell_m / 1000)^2)
  s <- c(elevation, rain, temperature, urban)
  names(s) <- c("elevation", "rainfall", "temperature", "urbanization")
  writeRaster(s, file.path(dir_out, sprintf("cov_stack_%s_5km.tif", year)),
              overwrite = TRUE)
  s
}), years)

# 5. Buffered extraction ------------------------------------------------------
# DHS displaces GPS points by up to 2 km (urban) and 5 km (rural, a few to
# 10 km), so covariates are averaged over a buffer of matching radius.
extract_year <- function(year) {
  pts <- clusters[[year]]
  pts$buffer_m <- ifelse(pts$URBAN_RURA == "U", 2000, 5000)
  buffers <- st_buffer(pts, dist = pts$buffer_m)
  vals <- exact_extract(stacks[[year]], buffers, "mean", progress = FALSE)
  names(vals) <- sub("^mean\\.", "", names(vals))
  bind_cols(pts, vals)
}
dat <- bind_rows(lapply(years, extract_year))

# Kilometres keep the PrevMap range parameter on a numerically stable scale.
xy <- st_coordinates(dat)
dat$utm_x_km <- xy[, 1] / 1000
dat$utm_y_km <- xy[, 2] / 1000

covs <- c("elevation", "rainfall", "temperature", "urbanization")
na_before <- colSums(is.na(st_drop_geometry(dat)[covs]))
n_before <- nrow(dat)
dat <- filter(dat, if_all(all_of(covs), ~ !is.na(.x)))

st_write(dat, file.path(dir_out, "mis_clusters_harmonized.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)

# 5b. Fill northern elevation gaps in the prediction grid ---------------------
# Done AFTER extraction so that cluster observations are unaffected. Only land
# north of the equator is filled; water stays NA.
patch <- project(rast("data/raw/rasters/elevation/KEN_north_patch.tif"),
                 template, method = "average")
water <- project(rast("data/raw/rasters/landuse/WorldCover_water_30s.tif"),
                 template, method = "average")
lat <- init(template, "y") > 10000000  # UTM 37S northing of the equator
for (year in years) {
  f <- file.path(dir_out, sprintf("cov_stack_%s_5km.tif", year))
  s <- rast(f) + 0  # load into memory before overwriting the file
  names(s) <- c("elevation", "rainfall", "temperature", "urbanization")
  target <- is.na(s$elevation) & !is.na(inside) & water <= 0.5 & lat
  s$elevation <- ifel(target, patch, s$elevation)
  writeRaster(s, f, overwrite = TRUE)
  left <- is.na(s$elevation) & !is.na(inside)
  cat(sprintf("%s elevation NA inside mask: %d (water %d, southern land %d, northern land %d)\n",
              year, global(left, "sum")[1, 1],
              global(left & water > 0.5, "sum", na.rm = TRUE)[1, 1],
              global(left & water <= 0.5 & !lat, "sum", na.rm = TRUE)[1, 1],
              global(left & water <= 0.5 & lat, "sum", na.rm = TRUE)[1, 1]))
}

# 6. Verification summary -----------------------------------------------------
cat("\n=== VERIFICATION ===\n")
cat("CRS:", st_crs(dat)$input, "\n")
cat("Clusters and children per year:\n")
print(st_drop_geometry(dat) |> group_by(year) |>
        summarise(clusters = n(), tested = sum(m_tested), positive = sum(y_pos),
                  pfpr = round(sum(y_pos) / sum(m_tested), 4)) |>
        as.data.frame())
cat("utm_x_km:", round(range(dat$utm_x_km), 1), "\n")
cat("utm_y_km:", round(range(dat$utm_y_km), 1), "\n")
cat("NA covariates before drop:",
    paste(covs, na_before, sep = "=", collapse = ", "),
    "| rows dropped:", n_before - nrow(dat), "\n")

cat("\nRasters (cells, extent in m, NA inside Kenya mask):\n")
files <- sort(list.files(dir_out, "\\.tif$", full.names = TRUE))
for (f in files) {
  r <- rast(f)
  na_in <- global(is.na(r) & !is.na(inside), "sum")[, 1]
  cat(sprintf("%-26s %d x %d x %d = %d px | ext %s | res %g | same grid %s | NA %s\n",
              basename(f), nrow(r), ncol(r), nlyr(r), ncell(r),
              paste(as.vector(ext(r)), collapse = ","), res(r)[1],
              compareGeom(r[[1]], template, stopOnError = FALSE),
              paste(na_in, collapse = "/")))
}
cat("Cells inside Kenya mask:", global(inside, "sum", na.rm = TRUE)[1, 1], "\n")
