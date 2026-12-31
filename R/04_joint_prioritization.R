# 04_joint_prioritization.R
# Purpose: combine malaria burden with access to care, find underserved
#          hotspots and rank counties and sub-counties.
# Inputs:  outputs/rasters/pfpr_{mean,exceed10}_{year}_5km.tif
#          outputs/rasters/travel_time_min_5km.tif
#          data/processed/pop_0_14_{year}_5km.tif
#          data/raw/boundaries/gadm/ (levels 1 and 2)
# Outputs: outputs/rasters/infected_children_{2015,2020,change}_5km.tif
#          outputs/rasters/hotspot_shift_5km.tif
#          outputs/tables/subcounty_priority_2020.csv, county_shift_2015_2020.csv
#          outputs/figures/bivariate_burden_access.png, hotspot_shift.png
# Usage:   Rscript R/04_joint_prioritization.R   (from the repository root)
#
# Note:    there is ONE travel-time surface (current roads, undated facility
#          list). Differences between years come from prevalence and
#          population only, never from changes in access.

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(dplyr)
  library(exactextractr)
  library(ggplot2)
  library(biscale)
})
options(timeout = 600)
if (!file.exists("AGENT.md")) stop("Run this script from the repository root.")

utm <- "EPSG:32737"
years <- c("2015", "2020")
exceed_cut <- 0.80  # at least 80% posterior probability that PfPR > 10%
time_cut <- 60      # minutes to care

# 1. Expected infected children -----------------------------------------------
# PfPR (6 months-14 years) x population aged 0-14. The population also contains
# infants under 6 months, so counts are very slightly overstated.
ras <- function(name) rast(file.path("outputs/rasters", name))
travel <- ras("travel_time_min_5km.tif")
pop <- prev <- exceed <- infected <- list()
for (y in years) {
  pop[[y]] <- rast(sprintf("data/processed/pop_0_14_%s_5km.tif", y))
  prev[[y]] <- ras(sprintf("pfpr_mean_%s_5km.tif", y))
  exceed[[y]] <- ras(sprintf("pfpr_exceed10_%s_5km.tif", y))
  compareGeom(prev[[y]], travel, pop[[y]])
  infected[[y]] <- prev[[y]] * pop[[y]]
  names(infected[[y]]) <- paste0("infected_", y)
  writeRaster(infected[[y]],
              sprintf("outputs/rasters/infected_children_%s_5km.tif", y),
              overwrite = TRUE)
}
change <- infected[["2020"]] - infected[["2015"]]
names(change) <- "infected_change"
writeRaster(change, "outputs/rasters/infected_children_change_5km.tif",
            overwrite = TRUE)

# 2. Underserved hotspots -----------------------------------------------------
# A hotspot needs BOTH confident high transmission and poor access. Cells with
# no travel time (water) are not hotspots.
hot <- lapply(setNames(years, years), function(y) {
  h <- exceed[[y]] > exceed_cut & travel > time_cut
  ifel(is.na(h), 0, h)
})
# 1 = persistent (both years), 2 = emerging (2020 only), 3 = resolved.
shift <- ifel(hot[["2015"]] == 1 & hot[["2020"]] == 1, 1,
         ifel(hot[["2020"]] == 1, 2, ifel(hot[["2015"]] == 1, 3, 0)))
shift <- mask(shift, prev[["2020"]])
names(shift) <- "hotspot_shift"
writeRaster(shift, "outputs/rasters/hotspot_shift_5km.tif", overwrite = TRUE,
            datatype = "INT1U")
classes <- c("Persistent", "Emerging", "Resolved")

# 3. Aggregation to counties and sub-counties ---------------------------------
# GADM level 2 units are constituencies, which match sub-counties in most cases.
admin <- function(level) {
  f <- sprintf("data/raw/boundaries/gadm/gadm41_KEN_%d_pk.rds", level)
  st_as_sf(project(unwrap(readRDS(f)), utm))
}

# Counts are summed with each pixel split by the fraction inside the polygon.
layers <- list()
for (y in years) {
  under <- ifel(is.na(travel), 0, travel > time_cut)
  layers <- c(layers, setNames(list(
    pop[[y]], infected[[y]], pop[[y]] * under, infected[[y]] * under,
    pop[[y]] * hot[[y]],
    # population with a known travel time, the denominator of the mean below
    mask(pop[[y]], travel), pop[[y]] * travel
  ), paste0(c("children", "infected", "children_gt60", "infected_gt60",
              "children_hotspot", "children_timed", "child_minutes"), "_", y)))
}
for (k in 1:3) {
  layers[[paste0("cells_", tolower(classes[k]))]] <- shift == k
}
totals <- rast(layers)
names(totals) <- names(layers)

aggregate_to <- function(level) {
  poly <- admin(level)
  sums <- exact_extract(totals, poly, "sum", progress = FALSE)
  names(sums) <- names(totals)
  area_time <- exact_extract(travel, poly, "mean", progress = FALSE)
  ids <- st_drop_geometry(poly)[, c("NAME_1", if (level == 2) "NAME_2"),
                                drop = FALSE]
  names(ids) <- c("county", if (level == 2) "subcounty")
  out <- cbind(ids, sums, mean_travel_min = area_time)
  for (y in years) {
    # mean travel time as experienced by children, not by land area
    out[[paste0("child_travel_min_", y)]] <-
      out[[paste0("child_minutes_", y)]] / out[[paste0("children_timed_", y)]]
    out[[paste0("pfpr_", y)]] <-
      out[[paste0("infected_", y)]] / out[[paste0("children_", y)]]
  }
  out$infected_change <- out$infected_2020 - out$infected_2015
  out$geometry <- st_geometry(poly)
  st_as_sf(out) |> select(-starts_with("child_minutes"),
                          -starts_with("children_timed"))
}
sub <- aggregate_to(2)
county <- aggregate_to(1)

# Priority = infected children who are more than 60 minutes from care, the
# group least likely to be treated in time. Ties go to total infected children.
priority <- st_drop_geometry(sub) |>
  arrange(desc(infected_gt60_2020), desc(infected_2020)) |>
  mutate(rank = row_number()) |>
  select(rank, county, subcounty, infected_gt60_2020, children_gt60_2020,
         children_hotspot_2020, infected_2020, infected_2015, infected_change,
         pfpr_2020, pfpr_2015, child_travel_min_2020, mean_travel_min,
         starts_with("cells_"))
write.csv(priority, "outputs/tables/subcounty_priority_2020.csv",
          row.names = FALSE)

county_table <- st_drop_geometry(county) |>
  arrange(desc(infected_gt60_2020), desc(infected_2020))
write.csv(county_table, "outputs/tables/county_shift_2015_2020.csv",
          row.names = FALSE)

# 4. Bivariate choropleths ----------------------------------------------------
# Burden (infected children) against child-weighted travel time. Both years are
# classed TOGETHER so that a colour means the same thing in each panel.
long <- bind_rows(lapply(years, function(y) {
  sub |> transmute(county, subcounty, year = y,
                   burden = .data[[paste0("infected_", y)]],
                   time = .data[[paste0("child_travel_min_", y)]])
}))
long <- bi_class(long, x = burden, y = time, style = "quantile", dim = 3)
breaks <- function(v) signif(quantile(v, 0:3 / 3, na.rm = TRUE), 2)
message("tercile breaks, infected children: ",
        paste(breaks(long$burden), collapse = " / "))
message("tercile breaks, travel minutes: ",
        paste(breaks(long$time), collapse = " / "))

counties_line <- admin(1)
map <- ggplot() +
  geom_sf(data = long, aes(fill = bi_class), colour = "white", linewidth = 0.08,
          show.legend = FALSE) +
  geom_sf(data = counties_line, fill = NA, colour = "#3a3a38",
          linewidth = 0.2) +
  bi_scale_fill(pal = "BlueOr", dim = 3, na.value = "#d9d8d4") +
  facet_wrap(~ year) +
  coord_sf(datum = NA) +
  labs(title = "Malaria burden and travel time to care, by sub-county",
       subtitle = "Infected children aged 0-14 (modelled) and child-weighted travel minutes, in terciles.",
       caption = paste0(
         "Tercile cut-offs: infected children ",
         paste(breaks(long$burden)[2:3], collapse = " and "),
         "; travel minutes ", paste(breaks(long$time)[2:3], collapse = " and "),
         ".\nOne travel-time surface is used for both years.")) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", size = 12),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(10, 150, 10, 10))
legend <- bi_legend(pal = "BlueOr", dim = 3, xlab = "More infected",
                    ylab = "Longer travel", size = 8)
png("outputs/figures/bivariate_burden_access.png", width = 12, height = 6.5,
    units = "in", res = 300)
print(map)
print(legend, vp = grid::viewport(x = 0.93, y = 0.45, width = 0.14,
                                  height = 0.26))
invisible(dev.off())

# 5. Hotspot shift map --------------------------------------------------------
focus <- counties_line[counties_line$NAME_1 %in% c("Turkana", "Kajiado"), ]
shift_df <- as.data.frame(shift, xy = TRUE) |>
  mutate(class = factor(hotspot_shift, 0:3, c("Not a hotspot", classes)))
labels_at <- st_coordinates(st_point_on_surface(st_geometry(focus)))
cell_count <- function(k) global(shift == k, "sum", na.rm = TRUE)[1, 1]
shift_map <- ggplot() +
  geom_sf(data = admin(0), fill = "#d9d8d4", colour = NA) +
  # show.legend = TRUE keeps the key for a class with no pixels
  geom_raster(data = shift_df, aes(x, y, fill = class), show.legend = TRUE) +
  geom_sf(data = counties_line, fill = NA, colour = "#8a8984",
          linewidth = 0.15) +
  geom_sf(data = focus, fill = NA, colour = "#0b0b0b", linewidth = 0.8) +
  annotate("label", x = labels_at[, 1], y = labels_at[, 2],
           label = focus$NAME_1, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("Not a hotspot" = "#f0efec",
                               "Persistent" = "#4a3aa7",
                               "Emerging" = "#eb6834",
                               "Resolved" = "#257de0"),
                    drop = FALSE, name = NULL) +
  coord_sf(crs = utm, datum = NA) +
  labs(title = "Underserved malaria hotspots, 2015 to 2020",
       subtitle = "P(PfPR > 10%) above 0.8 and more than 60 minutes from care.",
       caption = paste0("Persistent: ", cell_count(1), " pixels; emerging: ",
                        cell_count(2), "; resolved: ", cell_count(3),
                        ". Access is held constant, so shifts reflect ",
                        "modelled prevalence only.")) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom",
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(10, 10, 10, 10))
ggsave("outputs/figures/hotspot_shift.png", shift_map, width = 8, height = 9,
       dpi = 300)

# 6. Console summary ----------------------------------------------------------
cell_sum <- function(r) global(r, "sum", na.rm = TRUE)[1, 1]
cat("\n=== TOTALS (children 0-14) ===\n")
for (y in years) {
  under <- travel > time_cut
  cat(sprintf(paste("%s: infected %.0f | infected >60 min %.0f |",
                    "children in underserved hotspots %.0f\n"),
              y, cell_sum(infected[[y]]), cell_sum(infected[[y]] * under),
              cell_sum(pop[[y]] * hot[[y]])))
}
cat("Hotspot pixels:", paste(classes, sapply(1:3, function(k)
  cell_sum(shift == k)), collapse = " | "), "\n")

cat("\n=== TOP 10 SUB-COUNTIES (2020) ===\n")
priority |>
  head(10) |>
  transmute(rank, county, subcounty,
            infected_gt60 = round(infected_gt60_2020),
            infected = round(infected_2020),
            pfpr = round(pfpr_2020, 3),
            travel_min = round(child_travel_min_2020)) |>
  print(row.names = FALSE)

cat("\n=== TURKANA AND KAJIADO ===\n")
county_table |>
  filter(county %in% c("Turkana", "Kajiado")) |>
  transmute(county, pfpr_2015 = round(pfpr_2015, 3),
            pfpr_2020 = round(pfpr_2020, 3),
            infected_2015 = round(infected_2015),
            infected_2020 = round(infected_2020),
            hotspot_kids_2015 = round(children_hotspot_2015),
            hotspot_kids_2020 = round(children_hotspot_2020),
            persistent = round(cells_persistent),
            emerging = round(cells_emerging),
            resolved = round(cells_resolved)) |>
  print(row.names = FALSE)
