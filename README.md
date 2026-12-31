# Kenya Malaria Access Atlas (2015–2020)

**Where are Kenyan children both likely to carry malaria parasites and far from care?**

A reproducible R workflow that combines model-based geostatistics, least-cost
travel time and child population on a 5 × 5 km grid, and turns them into
county and sub-county priority lists.

## Executive summary

| Children aged 0–14 | 2015 | 2020 |
|---|---|---|
| Modelled prevalence (child-population weighted) | 8.6% | 5.2% |
| Estimated infected children | 1,692,864 | 1,067,149 |
| Infected and more than 60 minutes from care | 6,840 | 9,362 |
| In underserved hotspots | 552 | 320 |

- **National burden fell, but the hard-to-reach burden did not.** Estimated
  infections fell by about 37%, while infections more than an hour from care
  rose by about 37%.
- **The priority list shifts to the north-west.** Turkana holds six of the top
  ten sub-counties in 2020. Turkana North alone accounts for about 4,700 of the
  9,362 hard-to-reach infections.
- **Turkana and Kajiado moved in opposite directions.** Modelled prevalence rose
  from 4.3% to 10.2% in Turkana and fell from 1.7% to 0.4% in Kajiado.
- **Treat the access figures as lower bounds.** Travel assumptions are
  optimistic, and each of these two counties has only 4 survey clusters per
  year. See [Data limitations](#data-limitations).

## Policy motivation

National averages hide the places where an infection is least likely to be
treated in time. A district can have moderate prevalence and still deserve
attention if its children are hours from a clinic, and a high-burden area with
good access may need prevention more than new services.

The project is inspired by the model-to-policy way of working associated with
the [Center for Epidemiological Modelling and Analysis (CEMA)](https://cema-africa.uonbi.ac.ke/)
at the University of Nairobi: start from a programme question, model with local
survey data, report uncertainty, and end with a ranked, mappable output. It is
an independent portfolio project, not affiliated with or endorsed by CEMA or the
Ministry of Health.

## Results

### Parasite prevalence, 2015 and 2020

![Predicted parasite prevalence in 2015 and 2020](outputs/figures/pfpr_2015_2020.png)

Transmission remains concentrated in the Lake Victoria basin. The coastal and
south-eastern belt seen in 2015 is much weaker in 2020, while modelled
prevalence rises in the north-west.

### Travel time to care

![Travel time to the nearest public or faith-based facility](outputs/figures/travel_time_min_5km.png)

| Median | 75th percentile | 90th percentile | Area over 60 min | Children over 60 min |
|---|---|---|---|---|
| 32 min | 74 min | 140 min | 31.0% | 0.6% |

Percentiles describe 5 km pixels, not people. Remote land is mostly sparsely
populated, hence the gap between the last two columns.

### Burden against access

![Bivariate map of infected children and travel time by sub-county](outputs/figures/bivariate_burden_access.png)

Classes are terciles pooled across both years. The top travel tercile starts at
only about 4 minutes (child-weighted), so it means "longer than most", not "far".

### Underserved hotspot shift: Turkana and Kajiado

![Hotspot shift map highlighting Turkana and Kajiado](outputs/figures/hotspot_shift.png)

A hotspot is a pixel with P(prevalence > 10%) above 0.8 **and** more than 60
minutes from care.

| | Hotspot pixels | Where |
|---|---|---|
| Persistent (both years) | 0 | none |
| Emerging (2020 only) | 13 | all in Turkana (Turkana West) |
| Resolved (2015 only) | 37 | includes 8 in Kajiado and 3 in Turkana |

### Top 10 priority underserved sub-counties, 2020

Ranked by estimated infected children living more than 60 minutes from care.
Source: [`subcounty_priority_2020.csv`](outputs/tables/subcounty_priority_2020.csv).

| Rank | Sub-county | County | Infected, > 60 min | All infected | Prevalence 2015 | Prevalence 2020 |
|---|---|---|---|---|---|---|
| 1 | Turkana North | Turkana | 4,702 | 10,163 | 5.9% | 18.5% |
| 2 | Turkana West | Turkana | 931 | 13,622 | 1.6% | 12.6% |
| 3 | North Horr | Marsabit | 635 | 3,955 | 1.7% | 6.0% |
| 4 | Loima | Turkana | 591 | 6,149 | 5.3% | 9.1% |
| 5 | Turkana East | Turkana | 509 | 2,065 | 5.5% | 11.3% |
| 6 | Turkana South | Turkana | 343 | 5,050 | 7.1% | 6.8% |
| 7 | Tiaty | Baringo | 298 | 6,246 | 2.8% | 7.9% |
| 8 | Laisamis | Marsabit | 201 | 1,222 | 0.9% | 2.1% |
| 9 | Unnamed in GADM ("unknown 2") | Turkana | 105 | 3,963 | 3.4% | 9.3% |
| 10 | Wajir South | Wajir | 105 | 726 | 0.9% | 0.5% |

County-level results are in
[`county_shift_2015_2020.csv`](outputs/tables/county_shift_2015_2020.csv).

## Methodology

**Survey data.** Kenya Malaria Indicator Surveys 2015 (245 clusters, 10,022
children tested) and 2020 (297 clusters, 11,528). The outcome is a rapid
diagnostic test result among de facto residents aged 6 months to 14 years.

**DHS displacement buffers.** DHS shifts cluster coordinates to protect
respondents, so covariates are averaged within 2 km of urban clusters and 5 km
of rural ones.

**Model-based geostatistics.** One binomial model per survey year, fitted by
Monte Carlo maximum likelihood with `PrevMap`:

```
y_i ~ Binomial(m_i, p_i)
logit(p_i) = d_i' β + S(x_i) + Z_i
```

`S` is a Gaussian process with a Matérn correlation function with κ = 0.5 (the
exponential case), and `Z` is cluster-level noise. Coordinates are in kilometres.

- **Covariates:** temperature, rainfall and log child population density (an
  urbanisation proxy). Elevation is excluded because it is almost collinear
  with temperature (r = -0.96).
- **Insecticide-treated nets (ITN) are excluded** to avoid reverse causality:
  nets are targeted at high-transmission areas, so coverage partly reflects
  prevalence and does not only reduce it.

| Cross-validation (5 random folds) | 2015 | 2020 |
|---|---|---|
| Correlation, predicted vs observed | 0.74 | 0.75 |
| RMSE | 0.132 | 0.103 |
| RMSE of a mean-only guess | 0.193 | 0.155 |

Parameter estimates with intervals are in
[`model_parameters.csv`](outputs/tables/model_parameters.csv).

**Least-cost travel time.** A 2 km friction surface combines road speeds (15 to
80 km/h by OpenStreetMap class) with off-road walking by Tobler's hiking
function. Open water is impassable unless a road crosses it. `gdistance`
accumulates cost from 5,748 public and faith-based facilities, and the result is
averaged to 5 km.

**Prioritisation.** Infected children = prevalence × population aged 0–14
(WorldPop). Results are summed to GADM counties and sub-counties with
`exactextractr`.

## Reproducibility

Built on Windows with R 4.6.2.

**1. Restore packages.**

```r
renv::restore()
```

`PrevMap` was archived from CRAN, so the lockfile points to version 1.5.4 in the
CRAN archive. A restore on a clean machine has not been tested.

**2. Add the two manual inputs.** Neither is included in this repository.

- **DHS/MIS data:** register with [The DHS Program](https://dhsprogram.com/),
  request the Kenya MIS 2015 and 2020 person recodes (PR, Stata) and GPS
  clusters (GE), and unzip them as below. DHS microdata must not be
  redistributed.

  ```
  data/raw/mis/KEPR7ADT/KEPR7AFL.DTA     data/raw/mis/KEGE7AFL/KEGE7AFL.shp
  data/raw/mis/KEPR81DT/KEPR81FL.DTA     data/raw/mis/KEGE81FL/KEGE81FL.shp
  ```

  Keep each shapefile's companion files beside it.
- **KMHFL facility list:** save it as
  `data/raw/kmhfl/healthcare_facilities.csv`, with columns `Type`, `Owner`,
  `Latitude` and `Longitude`.

**3. Run the scripts in order from the repository root.**

```powershell
Rscript R/00_download_open_data.R     # open data (several GB)
Rscript R/01_data_prep.R              # clusters and covariate stacks
Rscript R/02_geostat_model.R          # prevalence models (the slowest step)
Rscript R/03_access_surface.R         # travel-time surface
Rscript R/04_joint_prioritization.R   # hotspots, rankings, maps
```

If `Rscript` is not on your PATH, use the full path, for example
`C:\Program Files\R\R-4.6.2\bin\Rscript.exe`. If a WorldPop download is
interrupted and will not resume, delete its `.part` file and run step 00 again.

OpenStreetMap is downloaded as the current snapshot, so a later run will give
somewhat different travel times.

## Data limitations

**Surveys**

- **KMIS 2020 is the latest national malaria biomarker survey used here.** The
  DHS Program lists [KMIS 2025 as cancelled](https://www.dhsprogram.com/methodology/survey/survey-display-622.cfm).
  The atlas therefore does not describe current conditions.
- **Sparse areas are extrapolated.** Marsabit's surveys found 1 positive child
  out of 315 across both years, yet two of its sub-counties rank in the top ten.
  Verify such results locally before acting on them.
- **Uncertainty is large where surveys are few.** The spatial variance and range
  have wide intervals, especially in 2020. Random cross-validation folds are
  likely to overstate accuracy far from any survey cluster.

**Facilities**

- **The KMHFL CSV has no operational status or KEPH level.** Level is
  approximated from facility type, every listed facility is assumed open, and
  the file is undated.

**Travel time**

- **Motorised travel assumptions are optimistic.** A vehicle is assumed to be
  available on every road, a 2 km cell crossed by a road gets road speed
  throughout, and waiting, weather and road condition are ignored.
- **Roads are from December 2026** and are used for both years, so changes
  between 2015 and 2020 reflect prevalence and population, not access.

**Elevation**

- **The source elevation file stops at 4.8°N.** Northern land in the covariate
  stacks is patched with Copernicus 90 m elevation. **29 pixels remain without
  elevation:** 10 water and 19 southern land pixels.
- The patch does not change the prevalence estimates, because elevation is not
  a model covariate. The travel-time step does not use the patch and treats
  land without elevation as flat.

**Population**

- Counts cover ages 0–14, including infants under 6 months who were not tested,
  so infected-child totals are slightly overstated.

## Data sources

[The DHS Program](https://dhsprogram.com/) (MIS 2015, 2020) · Kenya Master
Health Facility List · [GADM](https://gadm.org/) boundaries ·
[WorldPop](https://www.worldpop.org/) population ·
[CHIRPS](https://www.chc.ucsb.edu/data/chirps) rainfall ·
[WorldClim](https://www.worldclim.org/) temperature · SRTM and Copernicus
elevation · ESA WorldCover water ·
[OpenStreetMap](https://www.openstreetmap.org/copyright) roads via Geofabrik
(© OpenStreetMap contributors).
