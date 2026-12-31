# 00_download_open_data.R
# Purpose: fetch the open datasets for the Kenya Malaria Access Atlas (2015-2020).
# Inputs:  none (internet access only).
# Outputs: data/raw/{boundaries,rasters,worldpop,osm}/
# Usage:   Rscript R/00_download_open_data.R   (from the repository root)
# Files already on disk are skipped, so the script is safe to re-run.

options(timeout = 600)

suppressPackageStartupMessages({
  library(terra)
  library(geodata)
  library(curl)
})

if (!file.exists("AGENT.md")) stop("Run this script from the repository root.")

dir_boundaries <- "data/raw/boundaries"
dir_rasters    <- "data/raw/rasters"
dir_worldpop   <- "data/raw/worldpop"
dir_osm        <- "data/raw/osm"
for (d in c(dir_boundaries, dir_rasters, dir_worldpop, dir_osm)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

failures <- character()
step <- function(label, expr) {
  message("== ", label)
  tryCatch(expr, error = function(e) {
    failures <<- c(failures, paste0(label, ": ", conditionMessage(e)))
    message("   FAILED: ", conditionMessage(e))
  })
}

# Download to a .part file so an interrupted transfer is never mistaken for a
# complete one. A later attempt resumes the .part file, which matters on slow
# links; only a stalled transfer (not a slow one) is abandoned.
fetch <- function(url, dest, tries = 5) {
  if (file.exists(dest)) return(invisible(dest))
  part <- paste0(dest, ".part")
  for (i in seq_len(tries)) {
    res <- multi_download(url, part, resume = TRUE, progress = FALSE,
                          connecttimeout = 30, low_speed_limit = 1000,
                          low_speed_time = 120)
    if (isTRUE(res$success) && res$status_code %in% c(200, 206, 416)) {
      if (!file.rename(part, dest)) stop("could not rename ", part)
      return(invisible(dest))
    }
    # An HTTP error leaves the server's error page in .part: discard it.
    if (isTRUE(res$status_code >= 400)) {
      unlink(part)
      break
    }
  }
  stop("download failed (HTTP ", res$status_code, ") ", res$error, " ", url)
}

# geodata skips existing files itself; it returns NULL if a download fails.
require_result <- function(x) {
  if (is.null(x)) stop("download failed (see warnings)")
  x
}

# 1. GADM boundaries ----------------------------------------------------------
for (lvl in 0:2) {
  step(paste("GADM level", lvl),
       require_result(gadm("KEN", level = lvl, path = dir_boundaries)))
}

# 2. SRTM elevation (~1 km) ---------------------------------------------------
step("SRTM elevation",
     require_result(elevation_30s(country = "KEN", path = dir_rasters)))

# Water fraction (~1 km, global file): lakes block walking in stage 3.
step("Water fraction",
     require_result(landcover("water", path = dir_rasters)))

# Northern elevation patch: the Kenya SRTM file follows a tighter outline than
# the GADM boundary and stops at 4.8 degrees N. Copernicus 90 m tiles are read
# only where northern land lacks elevation, and saved at ~900 m.
step("Northern elevation patch", {
  out <- file.path(dir_rasters, "elevation", "KEN_north_patch.tif")
  if (!file.exists(out)) {
    kenya <- require_result(gadm("KEN", level = 0, path = dir_boundaries))
    dem <- rast(file.path(dir_rasters, "elevation", "KEN_elv_msk.tif"))
    dem <- extend(dem, ext(kenya) + 0.1)
    gap <- mask(ifel(is.na(dem), 1, NA), kenya, touches = TRUE)
    xy <- crds(gap)
    xy <- xy[xy[, 2] > 0, , drop = FALSE]
    # A 0.05 degree margin covers the whole of each 5 km cell touching a gap.
    corners <- do.call(rbind, lapply(c(-0.05, 0.05), function(dx)
      do.call(rbind, lapply(c(-0.05, 0.05), function(dy)
        cbind(floor(xy[, 1] + dx), floor(xy[, 2] + dy))))))
    corners <- unique(corners[corners[, 2] >= 0, , drop = FALSE])
    tiles <- lapply(seq_len(nrow(corners)), function(i) {
      id <- sprintf("Copernicus_DSM_COG_30_N%02d_00_E%03d_00_DEM",
                    corners[i, 2], corners[i, 1])
      r <- rast(sprintf("/vsicurl/https://copernicus-dem-90m.s3.amazonaws.com/%s/%s.tif",
                        id, id))
      aggregate(r, fact = 10, fun = "mean", na.rm = TRUE)
    })
    patch <- if (length(tiles) > 1) merge(sprc(tiles)) else tiles[[1]]
    part <- file.path(tempdir(), "patch.tif")
    writeRaster(patch, part, overwrite = TRUE)
    if (!file.copy(part, out)) stop("could not write ", out)
  }
})

# 3. WorldClim mean temperature ----------------------------------------------
step("WorldClim tavg",
     require_result(worldclim_country("KEN", var = "tavg", path = dir_rasters)))

# 4. CHIRPS annual precipitation ----------------------------------------------
chirps_annual <- function(year) {
  out <- file.path(dir_rasters, sprintf("chirps_%d.tif", year))
  if (file.exists(out)) return(invisible(out))

  kenya <- require_result(gadm("KEN", level = 0, path = dir_boundaries))
  tmp <- file.path(tempdir(), paste0("chirps_", year))
  dir.create(tmp, showWarnings = FALSE)
  on.exit(unlink(tmp, recursive = TRUE))

  # UCSB is the primary source. If it is unreachable, use Digital Earth
  # Africa's copy of the same CHIRPS v2.0 monthly grids; those are cloud-
  # optimised, so /vsicurl reads only the Kenya window.
  ucsb <- "https://data.chc.ucsb.edu/products/CHIRPS-2.0/africa_monthly/tifs/"
  mirror <- paste0("https://deafrica-input-datasets.s3.af-south-1.amazonaws.com/",
                   "rainfall_chirps_monthly/")
  ucsb_up <- !inherits(try(curl_fetch_memory(
    ucsb, new_handle(connecttimeout = 30, timeout = 60, nobody = TRUE)),
    silent = TRUE), "try-error")
  message("   source: ", if (ucsb_up) "UCSB CHC" else "Digital Earth Africa")

  months <- lapply(sprintf("%02d", 1:12), function(m) {
    r <- if (ucsb_up) {
      name <- sprintf("chirps-v2.0.%d.%s.tif.gz", year, m)
      gz <- fetch(paste0(ucsb, name), file.path(tmp, name))
      rast(paste0("/vsigzip/", normalizePath(gz, winslash = "/")))
    } else {
      rast(sprintf("/vsicurl/%schirps-v2.0_%d.%s.tif", mirror, year, m))
    }
    # Crop to Kenya plus 0.5 degrees so reprojection has no edge gaps.
    r <- crop(r, ext(kenya) + 0.5, snap = "out")
    classify(r, cbind(-Inf, 0, NA), right = FALSE)  # -9999 is nodata
  })

  total <- sum(rast(months))  # NA if any month is missing
  names(total) <- paste0("precip_mm_", year)
  part <- file.path(tmp, "annual.tif")
  writeRaster(total, part)
  if (!file.copy(part, out)) stop("could not write ", out)
  invisible(out)
}
for (yr in c(2015, 2020)) step(paste("CHIRPS", yr), chirps_annual(yr))

# 5. WorldPop constrained age-sex rasters (R2025A) ----------------------------
# 100 m, one GeoTIFF per age-sex band, so only ages 00, 01, 05 and 10 are
# fetched. A copy already in data/raw/rasters/ counts as present.
bands <- expand.grid(sex = c("f", "m"), age = c("00", "01", "05", "10"),
                     year = c(2015, 2020), stringsAsFactors = FALSE)
worldpop_files <- character()
for (i in seq_len(nrow(bands))) {
  b <- bands[i, ]
  name <- sprintf("ken_%s_%s_%d_CN_100m_R2025A_v1.tif", b$sex, b$age, b$year)
  found <- Filter(file.exists, file.path(c(dir_rasters, dir_worldpop), name))
  dest <- if (length(found)) found[[1]] else file.path(dir_worldpop, name)
  worldpop_files <- c(worldpop_files, dest)
  step(paste("WorldPop", name), fetch(
    sprintf(paste0("https://data.worldpop.org/GIS/AgeSex_structures/",
                   "Global_2015_2030/R2025A/%d/KEN/v1/100m/constrained/%s"),
            b$year, name),
    dest))
}

# 6. Geofabrik OSM roads ------------------------------------------------------
step("OSM roads", {
  parts <- file.path(dir_osm, paste0("gis_osm_roads_free_1.",
                                     c("shp", "shx", "dbf", "prj")))
  if (!all(file.exists(parts))) {
    zip <- fetch(paste0("https://download.geofabrik.de/africa/kenya/",
                        "kenya-latest-free.shp.zip"),
                 file.path(dir_osm, "kenya-latest-free.shp.zip"))
    entries <- unzip(zip, list = TRUE)$Name
    roads <- grep("^gis_osm_roads_free_1\\.[A-Za-z]+$", entries, value = TRUE)
    if (!length(roads)) stop("roads layer not found in ", zip)
    unzip(zip, files = roads, exdir = dir_osm)
    if (!all(file.exists(parts))) stop("extraction incomplete; zip kept")
    unlink(zip)
  }
})

# Checklist -------------------------------------------------------------------
# data/raw/mis and data/raw/kmhfl are supplied by hand, so they are not listed.
listed <- unique(c(
  list.files(c(dir_boundaries, dir_rasters, dir_osm, dir_worldpop),
             recursive = TRUE, full.names = TRUE),
  worldpop_files[file.exists(worldpop_files)]
))
cat("\nDownloaded files\n")
for (f in sort(listed)) {
  cat(sprintf("[x] %-72s %9.2f MB\n", f, file.size(f) / 1024^2))
}
cat(sprintf("\n%d files, %.1f MB in total\n",
            length(listed), sum(file.size(listed)) / 1024^2))

if (length(failures)) {
  cat("\nFAILED:\n", paste("[ ]", failures, collapse = "\n "), "\n", sep = "")
  quit(status = 1)
}
