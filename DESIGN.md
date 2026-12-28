# kinos: package design

Working plan for turning the snowpix R workflow (scripts 01–07 + project_pixels.R) into an R package.
The algorithm stays the same; what changes is how it is called, where its inputs come from and how
its outputs are stored. Pure R (no Python, no compiled code unless a step gains a lot from it).

## 1. What a user does

```r
library(snowman)
library(kinos)

# 1. snowman: images, classification and multi-year snow variables (as now)
image_df <- extract_landsat(aoi, site_name = "kilpis", base_landsat_dir = snow_dir, ...)
calc_predictors(image_df, "kilpis", snow_dir)
classify_landsat(image_df, "kilpis", snow_dir)
calc_snow_variables(image_df, "kilpis", snow_dir)

# 2. kinos: one call, or step by step
ls <- kinos_landscape("kilpis", snowman_dir = snow_dir)   # outputs in <snow_dir>/kilpis/kinos/
run_kinos(ls)                       # all steps below; finished steps are skipped

# step by step
sample_pixels(ls, points = my_points)     # optional study points
prepare_observations(ls)
prepare_weather(ls, source = "era5land")  # downloads ERA5-Land time series (cached)
fit_snow_model(ls)                        # daily model + hindcast
reconstruct_snow(ls)                      # anchored to the Landsat observations
snow_trends(ls)
map_snow(ls)                              # annual 30 m maps

annual <- read_annual(ls)                 # tidy table: pixel x year x metric
```

Many landscapes: `run_kinos(c("site1", "site2", ...), snowman_dir, kinos_dir)` loops over them and
skips finished steps; `kinos_status(kinos_dir)` gives a progress table. Everything works interactively
in RStudio (no Slurm or config files needed).

## 2. Core objects

**Landscape** (`kinos_landscape()`): a small object pointing to one landscape folder (by default
`<snowman_dir>/<site>/kinos/`, so all data of an area are in one folder; `out_dir` for elsewhere). It stores
the site name, the snowman folder, the output folder, the AOI (taken from the snowman outputs if not
given) and the settings. It is saved as `kinos.rds` in the output folder, so a landscape can be
reopened later with `kinos_landscape(out_dir = ...)`. Every step function takes it as its first
argument, writes its results into the folder, and returns the landscape invisibly (so steps can be
piped).

**Settings** (`kinos_settings()`): the current `cfg` list as defaults, grouped (`pixels`, `weather`,
`model`, `assim`, `metrics`, `maps`). Change with `kinos_settings(n_random = 2000, assim =
list(sd = ...))`. Values that are detected per landscape (season regime, start of the hydrological
year, ERA5 reference elevation) are stored in the landscape when they are first detected.

**Weather** (`kinos_weather`): one format for every weather source and for projections: a list of
`cells` (one row per weather cell: `cell_id, lon, lat, elev, land, weight, dist_km`) and `daily`
(one row per cell and day: `cell_id, date, T, P, SW`; degC, mm/day, W/m2 downward solar radiation).

## 3. Functions, mapped to the snowpix steps

| Step | snowpix script | kinos function | Output in the landscape folder |
| --- | --- | --- | --- |
| Setup | 00_setup.R, config.R | `kinos_landscape()`, `kinos_settings()` | `kinos.rds` |
| Pixels | 01_pixels.R | `sample_pixels()` | `pixels.rds`, `season.csv` |
| Observations | 02_observations.R | `prepare_observations()` | `obs.rds`, `scenes.rds` |
| Weather | 00_era5_land_fraction.R, 03_weather.R | `get_weather()` (data, done), `prepare_weather()` (features) | `weather/cells.csv`, `weather/daily.csv.gz`, `features.rds` (temporary) |
| Daily model + hindcast | 04_daily_model.R | `fit_snow_model()` | `model/` (GBM + projection kit), `annual_model.csv` |
| Reconstruction | 05_assimilate.R | `reconstruct_snow()` | `annual_recon.csv`, `scenes_removed.csv` |
| Annual series | (merging in 06/07) | `read_annual()` | none (reads the two tables) |
| Trends | 06_trends.R | `snow_trends()` | `pixel_trends.csv` |
| Maps | 07_maps.R, scd_trend_map.R | `map_snow()`, `map_trend()`, `mosaic_maps()` | `maps/*.tif` |
| Projections (planned, not in the package) | project_pixels.R | `project_snow(ls, weather)`, `delta_weather()` | `projection/<name>.csv` |
| Everything | slurm/run_cells.sh | `run_kinos()`, `kinos_status()` | |

Later (from the full snowpix workflow): `validate_snow()` (withheld scenes and years, out-of-fold
skill), `snow_sensitivity()` (+1 degC / +10 % precipitation counterfactuals and trend attribution),
uncertainty draws in `reconstruct_snow(n_samples = )`, daily output.

## 4. Weather module

`get_weather(ls, source = c("era5land", "era5", "rasters"), years, ...)`

- **era5land** (default): CDS "ERA5-Land hourly time-series" (`reanalysis-era5-land-timeseries`),
  one point request per 0.1 degree cell, CSV format, summed to daily values in local solar time.
  Variables: 2 m temperature, total precipitation, surface solar radiation downwards. Starts 1950.
- **era5**: the same on "ERA5 hourly time-series" (`reanalysis-era5-single-levels-timeseries`),
  0.25 degree, from 1940; sea-dominated cells left out by land fraction.
- **rasters**: existing daily GeoTIFF archives (one file per variable and year), with a variable map
  of file-name pattern, scale and offset (`era_var_map()`).
- Cells: those under the AOI (plus a buffer) that are valid land cells; if none, the nearest valid
  cells (snapping as in the LIFEPLAN scripts).
- Cache: one file per cell and source in a shared cache folder (`tools::R_user_dir("kinos", "cache")`
  or `options(kinos.cache = )`), so neighbouring landscapes reuse cells. Downloads resume after an
  interruption; for many landscapes, `get_weather()` on a list submits all missing cells at once.
- CDS client: plain httr2 (from the LIFEPLAN `cds_helpers.R`), key from `CDSAPI_KEY` or
  `~/.cdsapirc`; clear messages for a missing key or an unaccepted licence.
- Bundled in `inst/extdata/`: ERA5-Land validity mask and orography, ERA5 land-sea mask and
  orography (global, compressed GeoTIFFs), so there is no setup download.
- Glaciers: ESA WorldCover snow-and-ice class from `snow_vars.tif` by default; RGI outlines optional.
- Coastline for the distance-to-sea map predictor: Natural Earth, downloaded once into the cache.

## 5. Package layout

```
DESCRIPTION, NAMESPACE, NEWS.md, README.md, DESIGN.md
R/
  landscape.R        kinos_landscape(), print/summary methods, folder checks
  settings.R         kinos_settings() and defaults
  weather_cds.R      CDS client (submit, poll, download), key handling
  weather_cells.R    cell selection, snapping, land fraction, cache
  weather_sources.R  get_weather() for era5land / era5 / rasters, hourly -> daily
  weather_features.R prepare_weather(): elevation bands, memories, pixel snowpacks
  pixels.R           sample_pixels(), static context, clusters, season regime
  observations.R     prepare_observations(), scene QC, soft labels
  daily_model.R      fit_snow_model(), cross-fitting, model-only series, projection kit
  assimilate.R       reconstruct_snow(), banded solver, tuning, scene QC
  metrics.R          annual melt-out / onset / snow-day sum, read_annual()
  trends.R           snow_trends() (incl. censored melt-out trend)
  maps.R             map_snow(), map_trend(), mosaic_maps()
  projection.R       project_snow(), delta_weather() (planned, not in the package)
  run.R              run_kinos(), kinos_status()
  utils.R            dates and hydrological years, messages, file writing
inst/extdata/        ERA5 / ERA5-Land invariant grids
tests/testthat/      small synthetic landscape (a few hundred pixels, few years, fake weather)
vignettes/           kinos.Rmd (workflow), weather.Rmd (CDS setup and sources)
```

Imports: terra, sf, lightgbm, httr2, data.table (or base), snowman (shared helpers: sensor checks,
parallel set-up). Suggests: rnaturalearth, testthat, knitr.

## 6. Build order

1. Skeleton, settings, landscape object, weather module (testable offline with a mocked CDS).
2. Pixels, observations, weather features (ports of 01–03).
3. Daily model and reconstruction (04–05) and annual output. Check: the same landscape run with the
   light workflow and with kinos gives the same annual tables (same seeds and settings).
4. Trends, maps, `run_kinos()`, `kinos_status()`.
5. Projections (delta change), sensitivity, validation.
6. Vignettes, pkgdown site.

## 7. Decisions

- Separate package from snowman; snowman outputs are the input. Pure R; GPU versions stay separate.
- ERA5-Land is the default weather (hindcasts from 1950); ERA5 for 1940–1949.
- Downward solar radiation (ssrd) replaces net solar radiation: incoming sunlight only, no ERA5 snow
  albedo in a predictor of snow.
- The pixel-sample design stays: the model runs on a stratified pixel sample; maps come from per-year
  spatial models (step 07).
