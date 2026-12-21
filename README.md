# kinos

Pekka Niittynen

kinos (Finnish for *snowdrift*) reconstructs the daily snow cover of 30 m pixels in Arctic and
mountain landscapes since 1984, and hindcasts it back to 1950 (or 1940). It combines two sources
that are incomplete on their own. Landsat images, classified by the
[snowman](https://github.com/poniitty/snowman) package, see each pixel, but only on clear-sky
overpass days. The ERA5-Land (or ERA5) reanalysis is continuous in time but coarse. A daily model
learns what the weather implies for each pixel. A correction step then bends that expectation
towards each year's images. The same model can later be driven with other weather, e.g. climate
projections or forecasts.

Results per sampled pixel and hydrological year:

- melt-out day;
- snow onset day;
- number of snow-covered days;
- their trends;
- annual maps of the whole landscape.

**Status: in development.** All steps run on real landscapes. They have been tested on Kilpisjärvi
(NW Finland) and Adventdalen (Svalbard) windows and on a synthetic landscape with a known snow
cover. Defaults may still change.

## Installation

```r
install.packages("lightgbm")             # the snow model (not installed automatically)
# install.packages("pak")
pak::pak(c("poniitty/snowman", "poniitty/kinos"))
```

Some steps run on several R processes, and those processes load the installed kinos. Reinstall
after each update.

## Weather data: one-time set-up

kinos downloads hourly time series from the Copernicus Climate Data Store (CDS) and turns them into
daily weather:

- ERA5-Land (default): 0.1°, from 1950;
- ERA5: 0.25°, from 1940.

1. Create a free account at <https://cds.climate.copernicus.eu>.
2. Make the personal access token from your profile page available to R, e.g. as
   `CDSAPI_KEY=<token>` in `~/.Renviron` (or `key: <token>` in `~/.cdsapirc`).
3. Accept the licences once on the dataset pages:
   [ERA5-Land time series](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries) and
   [ERA5 time series](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels-timeseries).

Downloads are cached per weather cell (`options(kinos.cache = "/path")`), so neighbouring landscapes
share them. An existing archive of daily GeoTIFFs can be used instead (`get_weather(source = "rasters")`).

## Workflow

kinos works on a snowman landscape folder `<snowman_dir>/<site>/`. It needs these snowman outputs:

- the scene table;
- the classifications;
- `snow_variables.tif` from `snowman::calc_snow_variables()`;
- the raw images, as long as the geolocation check has not been run.

kinos writes everything into the subfolder `kinos/`.

```r
library(kinos)

ls <- kinos_landscape("kilpisjarvi", snowman_dir = "/scratch/project/kinos", aoi = aoi,
                      settings = kinos_settings(threads = 4))

ls <- check_geolocation(ls)       # 1. find misplaced Landsat scenes, register shifted ones
ls <- get_weather(ls)             # 2. ERA5-Land daily weather of the landscape's cells
ls <- sample_pixels(ls)           # 3. stratified pixel sample (+ optional study points)
ls <- prepare_observations(ls)    # 4. soft snow labels of the pixels from every kept scene
ls <- prepare_weather(ls)         # 5. weather memories on elevation bands
ls <- fit_snow_model(ls)          # 6. daily model, cross-fitted by year blocks; hindcast
ls <- reconstruct_snow(ls)        # 7. corrections towards each year's images
ls <- snow_trends(ls)             # 8. per-pixel trends
ls <- map_snow(ls)                # 9. annual maps of the landscape
ls <- map_trends(ls, c(1976, 2026)) # 10. trend maps, masked by snow persistence

# or steps 3-9 and the analyses below at once; finished steps are skipped
ls <- run_kinos(ls)

# analyses (fast: seconds to a minute each)
ls <- model_daily(ls)             # daily snow of the model for every weather year (stored, compressed)
landscape_snow(ls)                # snow-covered share of the whole landscape per day; its timing and trends
climate_controls(ls)              # per pixel: winter vs spring, temperature vs snowfall control of melt-out
thermal_exposure(ls, "recon")     # degree days / radiation of the snow-free period; climate vs snow part
change_controls(ls)               # where trends and variability are largest (terrain, mean snow)
kinos_summary(ls)                 # summary/: key numbers, one pixel table, README of all outputs
r <- downscale_weather(ls, as.Date(c("2020-06-01", "2020-08-31")), fun = "mean")  # T and SW at 30 m
kn <- collect_summaries("<out_dir>")  # key numbers of many landscapes, long and wide

# driver analyses (optional; each reruns the fitted model with modified weather)
se <- snow_sensitivity(ls, dT = 1, dP = 0.10)         # response to warmth and to snowfall, control index
at <- attribute_trends(ls, period = c(1976, 2026))    # trends due to warming / precipitation change
ad <- annual_drivers(ls)                              # model-free cross-check: melt-out ~ snowfall + warmth
```

| Output (in `<site>/kinos/`) | Contents | Read with |
|---|---|---|
| `summary/key_numbers.csv` | The main numbers, the same rows for every landscape | `collect_summaries()` |
| `summary/pixels.csv.gz` | One row per pixel with all its results | `read.csv()` |
| `summary/README.md` | What every output holds, with units | |
| `results/landscape_sca_daily.csv.gz` | Daily snow-covered area of the whole period (share, km2) with SE | `read.csv()` |
| `results/landscape_*.csv` | Landscape snow per year and month, trends | `read.csv()` |
| `results/annual_recon.csv.gz`, `annual_model.csv.gz` | Melt-out, onset and snow days per pixel and year | `read_annual()` |
| `results/pixel_trends.csv` | Per pixel: mean, trend and SE per metric and series; persistence class, survival trend | `read.csv()` |
| `results/maps/` | Annual maps (`<metric>_annual.tif`), trend maps (`trends_<first>_<last>.tif`) | `terra::rast()` |
| `results/climate_controls_*`, `exposure_*`, `change_*` | The analyses | `read.csv()` |
| `results/treeline.csv`, `tundra.gpkg`, `tundra.tif` | Treeline and the tundra above it (with the treeline mask) | `sf::st_read()` |
| `results/drivers/` | Sensitivity, trend attribution, annual drivers | `read.csv()` |
| `results/diagnostics/` | Model skill (`model_cv.csv`, `model_skill.csv`, ...), tuning, removed scenes, sensor effects | `read.csv()` |
| `weather/daily.csv.gz` | ERA5-Land daily T, P, SW, dewpoint (Td) and VPD (kPa, daily mean of hourly values) | `read_weather()` |
| `geolocation.csv`, `pixels.rds` | Scene geolocation check; the sampled pixels | `read_geolocation()`, `read_pixels()` |
| `features.rds`, `curves/`, `model/`, `daily/`, `obs.rds` | Working files: `clean_kinos(ls, "work")` removes them; `clean_kinos(ls, "final")` keeps only `summary/`, `results/`, `pixels.rds`, `kinos.rds` | |

Hydrological years start on 1 September by default and are named by the year they end in. The start
is detected from the snow climatology, or set in the settings. Melt-out and onset are days of the
hydrological year; 367 means the snow survived the summer. `kinos_settings()` lists every setting.

**Persistent snow.** Where snow survives the summer in some years, melt-out has no date in those
years. Each pixel therefore gets a persistence class from the share of such years: seasonal (none),
occasional (up to 20 %), frequent (20-80 %), perennial (80 % or more). Melt-out trends are censored
regressions for occasional pixels and are not given for frequent and perennial ones; onset trends
follow melt-out, snow-day trends are kept for frequent pixels; all non-seasonal pixels get a trend of
the survival probability (percentage points per decade).

**Uncertainty.** `kinos_settings(assim = list(n_samples = 20))` draws the corrections of the
reconstruction 20 times from their approximate posterior and adds the standard deviations of
melt-out, onset and snow days per pixel and year (`sdd_sd`, ...). It costs roughly 20 final fits.

## Scene geolocation

Some Landsat scenes, mostly Tier 2 TM, show another place or are off by up to a few kilometres. Their
snow classifications still look plausible, because the snowman classifiers also use fixed predictors
of the place. `check_geolocation()` therefore uses the images themselves, with two independent
references:

- **Fingerprints**: NDVI, NDSI and near-infrared patterns of every scene against a same-season Tier 1
  reference of other years, over shifts of up to 12 pixels.
- **Terrain shading**: the scene's brightness against the illumination of the DEM at the scene's own
  sun position (from its acquisition time), over shifts of up to 2.1 km, computed for all shifts at
  once with FFTs (about 0.5 s per scene on an 8 km window). Under snow and at low sun this match is
  strong (r about 0.5-0.65 in place), exactly where the fingerprints are weakest.

Then:

- scenes in place by either test are kept; shifts of up to 3 px are registered;
- TM scenes displaced farther (terrain peak) are registered when the fingerprints confirm the offset,
  or the terrain peak is very strong; unconfirmed ones fail;
- only scenes that match neither their place nor any position, over a large clear area, are left out.

On the 8 km Kilpisjarvi window 19 Landsat 5 scenes are now registered beyond the old 12-pixel search
(up to 2.2 km): 12 of them failed before, and 7 were kept at the wrong place. The column
`evidence` of `geolocation.csv` says which test decided.

The DEM is `predictors/COPDEM.tif` (Copernicus GLO-30, written by snowman), or `ALOSDEM.tif` of earlier
snowman versions.

## Clean-up

kinos never deletes data on its own. When all work on a landscape is done (also with ruska),
`clean_kinos()` removes the parts you name: intermediate files, models, observation tables, the raw
images or the snowman predictors. It first lists what would be removed:

```r
clean_kinos(ls, c("intermediate", "imagery"))                   # what would go, and how much
clean_kinos(ls, c("intermediate", "imagery"), dry_run = FALSE)  # remove it
```

## Other weather input

```r
# daily weather for any area, without a landscape
w <- get_weather(sf::st_read("my_area.gpkg"), source = "era5", years = c(1940, 2025))

# from an existing archive of daily GeoTIFFs
ls <- get_weather(ls, source = "rasters", dir = "/data/ERA5_daily",
                  vars = era_var_map(T = list(pattern = "2m_temperature", scale = 0.1, offset = -273.15),
                                     P = list(pattern = "total_precipitation", scale = 0.01),
                                     SW = list(pattern = "surface_solar_radiation_downwards", scale = 1 / 86400)))
```

## Related packages

- [snowman](https://github.com/poniitty/snowman): Landsat and Sentinel-2 download, snow
  classification and multi-year snow variables;
- ruska: vegetation phenology from the same images.

A method description is in preparation. Design notes are in [DESIGN.md](DESIGN.md), changes in
[NEWS.md](NEWS.md).
