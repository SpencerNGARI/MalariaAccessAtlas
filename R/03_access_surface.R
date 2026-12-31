# 03_access_surface.R
# Purpose: least-cost travel time (minutes) to the nearest public or faith-based
#          health facility able to manage malaria.
# Inputs:  data/raw/kmhfl/healthcare_facilities.csv
#          data/raw/osm/gis_osm_roads_free_1.shp
#          data/raw/rasters/elevation/KEN_elv_msk.tif
#          data/raw/rasters/landuse/WorldCover_water_30s.tif
#          data/raw/boundaries/gadm/  and  data/processed/ (from 01_data_prep.R)
# Outputs: outputs/rasters/travel_time_min_5km.tif
#          outputs/figures/travel_time_min_5km.png
# Usage:   Rscript R/03_access_surface.R   (from the repository root)

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(dplyr)
  library(ggplot2)
})
options(timeout = 600)
if (!file.exists("AGENT.md")) stop("Run this script from the repository root.")

crs_utm <- "EPSG:32737"
dir.create("outputs/rasters", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# 1. Health facilities --------------------------------------------------------
kmhfl <- read.csv("data/raw/kmhfl/healthcare_facilities.csv",
                  stringsAsFactors = FALSE, strip.white = TRUE)
cat("names(kmhfl):", paste(names(kmhfl), collapse = ", "), "\n")
for (v in c("Type", "Owner")) {
  cat("\nunique", v, ":\n")
  cat(paste0("  ", sort(unique(kmhfl[[v]]))), sep = "\n")
}

# This export has NO operational-status and NO KEPH-level column. Status is
# therefore not filtered (every listed facility is assumed open), and KEPH level
# is APPROXIMATED from facility type. Types that do not treat malaria (VCT,
# laboratory, dental, eye, radiology, blood, funeral, offices, projects,
# training, "Not in List") have no level and are dropped.
keph_from_type <- c(
  "dispensary" = 2, "medical clinic" = 2,
  "health centre" = 3, "medical centre" = 3, "nursing home" = 3,
  "maternity home" = 3, "rural health training centre" = 3,
  "sub-district hospital" = 4, "district hospital" = 4, "other hospital" = 4,
  "provincial general hospital" = 5,
  "national referral hospital" = 6
)

# Public and faith-based providers only: private, NGO, company, community and
# academic facilities are excluded as less reliably affordable or open to all.
owners_keep <- tolower(c(
  "Ministry of Health", "Local Authority", "Local Authority T Fund",
  "Other Public Institution", "Parastatal", "State Coorporation",
  "Community Development Fund",
  "Kenya Episcopal Conference-Catholic Secretariat",
  "Christian Health Association of Kenya", "Other Faith Based",
  "Supreme Council for Kenya Muslims"
))

adm0 <- readRDS("data/raw/boundaries/gadm/gadm41_KEN_0_pk.rds") |> unwrap()
bbox <- ext(adm0)

fac <- kmhfl |>
  mutate(keph = unname(keph_from_type[tolower(Type)])) |>
  filter(!is.na(keph), tolower(Owner) %in% owners_keep)
n_eligible <- nrow(fac)
fac <- fac |>
  filter(!is.na(Latitude), !is.na(Longitude),
         between(Longitude, xmin(bbox), xmax(bbox)),
         between(Latitude, ymin(bbox), ymax(bbox))) |>
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) |>
  st_transform(crs_utm)

cat("\nFacilities by approximate KEPH level:\n")
print(table(KEPH = fac$keph))
cat("Total:", nrow(fac), "| dropped for bad coordinates:",
    n_eligible - nrow(fac), "\n")

# 2. Friction surface at 2 km -------------------------------------------------
# The master 5 km grid comes from stage 1; urbanization is complete inside Kenya.
master <- rast("data/processed/cov_stack_2015_5km.tif")[["urbanization"]]
inside <- !is.na(master)

# Same origin as the master grid, padded to a multiple of 10 km so that 2 km
# cells can later be converted to 5 km exactly (via 1 km). 2 km keeps the
# transition matrix small enough for a 16 GB machine.
pad <- function(lo, hi) lo + ceiling((hi - lo) / 10000) * 10000
grid2 <- rast(xmin = xmin(master), xmax = pad(xmin(master), xmax(master)),
              ymin = ymin(master), ymax = pad(ymin(master), ymax(master)),
              resolution = 2000, crs = crs_utm)

# Off-road walking: Tobler's hiking function, about 5 km/h on flat ground and
# slower as slope rises. Slope is taken at ~1 km BEFORE averaging, otherwise
# smoothing the terrain first would hide steep ground.
elev <- rast("data/raw/rasters/elevation/KEN_elv_msk.tif")
slope <- terrain(elev, "slope", unit = "radians")
slope2 <- project(slope, grid2, method = "average")
# The elevation file stops at 4.8 degrees N, short of Kenya's northern tip, and
# has small coastal gaps. Those cells are treated as flat rather than impassable
# (the sea and lakes are removed by the water test below).
slope2 <- ifel(is.na(slope2), 0, slope2)
walk <- 6 * exp(-3.5 * abs(tan(slope2) + 0.05))  # km/h

# Open water cannot be walked across. The elevation layer records lake surfaces
# as ordinary ground, so a separate water-fraction layer is needed. A road
# through such a cell (causeway, bridge, shore) still makes it passable.
water <- project(rast("data/raw/rasters/landuse/WorldCover_water_30s.tif"),
                 grid2, method = "average")
walk <- ifel(!is.na(water) & water > 0.5, NA, walk)

# Road speeds (km/h). Link roads take the speed of their parent class. Paths,
# footways and service roads are left at walking speed.
road_speed <- list(
  "80" = c("motorway", "motorway_link", "trunk", "trunk_link"),
  "60" = c("primary", "primary_link"),
  "45" = c("secondary", "secondary_link"),
  "35" = c("tertiary", "tertiary_link"),
  "25" = c("residential", "unclassified"),
  "15" = c("track", paste0("track_grade", 1:5))
)
# One speed class is read at a time to limit memory use.
roads <- lapply(names(road_speed), function(kmh) {
  q <- sprintf("SELECT fclass FROM gis_osm_roads_free_1 WHERE fclass IN (%s)",
               paste0("'", road_speed[[kmh]], "'", collapse = ","))
  v <- project(vect("data/raw/osm/gis_osm_roads_free_1.shp", query = q), crs_utm)
  r <- rasterize(v, grid2, field = as.numeric(kmh))
  rm(v); gc()
  r
})

# The fastest available mode wins in each cell. A 2 km cell crossed by a road is
# given the road speed throughout, so local access time is slightly optimistic.
speed <- max(rast(c(list(walk), roads)), na.rm = TRUE)
speed <- mask(speed, project(adm0, crs_utm), touches = TRUE)
speed <- speed * 1000 / 60  # metres per minute (= 1 / friction)

# 3. Accumulated cost ---------------------------------------------------------
# Conductance is speed, averaged between neighbouring cells. geoCorrection
# divides by the step length (longer on diagonals), so accumulated cost comes
# out directly in minutes. gdistance requires a 'raster' object as input.
tr <- gdistance::transition(as(speed, "Raster"), transitionFunction = mean,
                            directions = 8)
tr <- gdistance::geoCorrection(tr, type = "c")

# A facility falling on an impassable cell (coast, lake shore) would be cut off,
# so it is moved to the centre of the nearest passable cell.
xy <- st_coordinates(fac)
off <- which(is.na(terra::extract(speed, xy)[, 1]))
if (length(off)) {
  land <- crds(speed, na.rm = TRUE)
  for (i in off) {
    xy[i, ] <- land[which.min((land[, 1] - xy[i, 1])^2 +
                              (land[, 2] - xy[i, 2])^2), ]
  }
}
cat("Facilities snapped to passable cells:", length(off), "\n")

time2 <- rast(gdistance::accCost(tr, xy))
crs(time2) <- crs_utm
# Cells outside Kenya and open water are also infinite; count only passable land
# that no facility can reach (e.g. islands).
unreachable <- global(is.infinite(time2) & !is.na(speed), "sum",
                      na.rm = TRUE)[1, 1]
time2 <- ifel(is.infinite(time2), NA, time2)

# 4. Align to the 5 km master grid --------------------------------------------
# 2 km and 5 km cells do not nest; splitting to 1 km and averaging 5 x 5 blocks
# gives the exact area-weighted mean.
time5 <- aggregate(disagg(time2, 2), fact = 5, fun = "mean", na.rm = TRUE)
time5 <- mask(crop(time5, master), master)
names(time5) <- "travel_time_min"
stopifnot(compareGeom(time5, master))
writeRaster(time5, "outputs/rasters/travel_time_min_5km.tif", overwrite = TRUE)

# 5. Summary ------------------------------------------------------------------
v <- values(time5, mat = FALSE)
land_px <- !is.na(v)
pop <- values(rast("data/processed/pop_0_14_2020_5km.tif"), mat = FALSE)
cat("\n=== TRAVEL TIME (minutes, 5 km pixels) ===\n")
water5 <- aggregate(disagg(water, 2), fact = 5, fun = "mean", na.rm = TRUE)
water5 <- values(crop(water5, master), mat = FALSE)
gap <- values(inside, mat = FALSE) == 1 & !land_px
cat("NA pixels that are mostly water:", sum(water5[gap] > 0.5, na.rm = TRUE),
    "of", sum(gap), "\n")
cat("CRS:", crs_utm, "| pixels:", sum(land_px), "| NA inside Kenya:",
    sum(values(inside, mat = FALSE) == 1 & !land_px),
    "| unreachable 2 km cells:", unreachable, "\n")
print(round(quantile(v[land_px], c(0.5, 0.75, 0.9, 0.99, 1)), 1))
cat(sprintf("Pixels > 60 min: %.1f%%\n", 100 * mean(v[land_px] > 60)))
cat(sprintf("Children 0-14 (2020) > 60 min: %.1f%%\n",
            100 * sum(pop[land_px & v > 60]) / sum(pop[land_px])))

# 6. Map ----------------------------------------------------------------------
# Travel time is heavily skewed, so it is shown in classes on a single-hue ramp
# (darker = further from care). Grey marks water.
labels <- c("0-15", "15-30", "30-60", "60-120", "120-240", "over 240")
map_df <- as.data.frame(time5, xy = TRUE) |>
  mutate(class = cut(travel_time_min, c(-Inf, 15, 30, 60, 120, 240, Inf), labels))
country <- st_as_sf(project(adm0, crs_utm))
counties <- readRDS("data/raw/boundaries/gadm/gadm41_KEN_1_pk.rds") |>
  unwrap() |> project(crs_utm) |> st_as_sf()

p <- ggplot() +
  geom_sf(data = country, fill = "#d9d8d4", colour = NA) +
  geom_raster(data = map_df, aes(x, y, fill = class)) +
  geom_sf(data = counties, fill = NA, colour = "#52514e", linewidth = 0.15) +
  scale_fill_manual(
    values = setNames(c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced",
                        "#1b64be", "#0e3d7e"), labels),
    drop = FALSE, name = "Minutes") +
  coord_sf(crs = crs_utm, datum = NA) +
  labs(title = "Travel time to the nearest public or faith-based health facility",
       subtitle = "Kenya, 5 km grid. Walking and road travel; grey = water.",
       caption = paste("Facility list (level approximated from type, opening",
                       "status unknown); roads: OpenStreetMap, December 2026.")) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        plot.caption = element_text(colour = "#52514e"),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(10, 10, 10, 10))
ggsave("outputs/figures/travel_time_min_5km.png", p, width = 8, height = 8.5,
       dpi = 300)
