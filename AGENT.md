# AGENT.md: Kenya Malaria Access Atlas (2015–2020)

## Environment
- Windows, R via VS Code, `renv` for package management.
- R is not on PATH; use `C:\Program Files\R\R-4.6.2\bin\Rscript.exe`.
- Run scripts from the repository root: `Rscript R/<script>.R`.

## Strict stack
`sf`, `terra`, `haven`, `dplyr`, `exactextractr`, `geodata`, `chirps`, `PrevMap`,
`gdistance`, `biscale`, `ggplot2`, `curl`.

Never use the retired packages `rgdal`, `rgeos` or `raster` in project code.
(`gdistance` depends on `raster` internally; do not call it directly beyond the
object conversion that `gdistance` requires.)

## Spatial standard
Project all vectors and rasters to **EPSG:32737** (WGS 84 / UTM Zone 37S) on a
uniform **5000 m × 5000 m** master grid.

## Windows safety
- Never use `parallel::mclapply()`.
- Set `options(timeout = 600)`.
- Scale UTM coordinates to kilometres (`X / 1000`, `Y / 1000`) before `PrevMap`.
- Keep `gdistance` friction surfaces at 1–2 km, then aggregate to 5 km.

## Git rules
Never commit `data/`, `outputs/rasters/`, `.dta`, `.tif`, `.tiff`, `.shp`, `.dbf`,
`.shx`, `.prj` or `.zip`.

## Data notes
- `data/raw/mis/` (DHS/MIS survey files) and `data/raw/kmhfl/` are supplied by
  hand and are read-only. DHS microdata must not be redistributed.
- WorldPop age-sex rasters are **100 m** (R2025A, constrained): people per pixel.
  Aggregate with `sum`, never `mean`. Bands: 00 = under 1, 01 = 1–4, 05 = 5–9,
  10 = 10–14 years.
- The OSM roads layer is a current snapshot, not a 2015 or 2020 one.

## Documentation & Commenting Rules
- **No extra Markdown files:** Do not create separate `.md` docs, changelogs, or summary reports in subfolders. Keep only `AGENT.md` (concise rules) and `README.md` (comprehensive project overview, methods, and results).
- **Rich inline code comments:** Every `.R` script must have a brief header block (purpose, inputs, outputs) and clear section comments explaining *why* each statistical or spatial choice is made (e.g., 2 km/5 km DHS buffers, excluding ITN to avoid reverse causality, scaling UTM to km for `PrevMap`).
- **Lean agent chat replies:** Print only brief completion confirmations, key QA metrics (row counts, CRS, NA checks), and errors—never paste full markdown write-ups or raw script contents into chat.
