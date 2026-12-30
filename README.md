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
- annual maps of the whole landscape, and one summary map file (decadal means, trends of several
  periods, year-to-year variability, climate controls);
- landscape-scale daily snow-covered area, climate controls of melt-out, the warming exposure added by
  earlier melt, and a one-page summary per landscape that stacks across hundreds of landscapes.

**Status: in development.** All steps run on real landscapes. They have been tested on Kilpisjärvi
(NW Finland), Andøya (coastal N Norway) and Adventdalen (Svalbard) windows and on a synthetic landscape with a known snow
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

- the scene table, with the geolocation check of `snowman::locate_landsat()` (version 0.3.0 or later);
- the classifications;
- `snow_variables.tif` from `snowman::calc_snow_variables()`.

The raw images are needed only at sites without that geolocation check (made with snowman 0.2.1 or earlier).

kinos writes everything into the subfolder `kinos/`.

```r
library(kinos)

ls <- kinos_landscape("kilpisjarvi", snowman_dir = "/scratch/project/kinos", aoi = aoi,
                      settings = kinos_settings(threads = 4))

ls <- check_geolocation(ls)       # 1. geolocation of the Landsat scenes: takes over snowman's check
ls <- get_weather(ls)             # 2. ERA5-Land daily weather of the landscape's cells
ls <- sample_pixels(ls, n = 3000) # 3. stratified pixel sample (+ optional study points); n capped at max_random
ls <- prepare_observations(ls)    # 4. soft snow labels of the pixels from every kept scene
ls <- prepare_weather(ls)         # 5. weather memories on elevation bands
ls <- fit_snow_model(ls)          # 6. daily model, cross-fitted by year blocks; hindcast
ls <- reconstruct_snow(ls)        # 7. corrections towards each year's images
ls <- snow_trends(ls)             # 8. per-pixel trends
ls <- map_snow(ls)                # 9. annual maps of the landscape
ls <- map_trends(ls, c(1976, 2026)) # 10. trend map of one period, masked by snow persistence
map_summary(ls)                   # 11. one GeoTIFF: decadal means, several trend periods, variability, controls

# or all steps and the analyses below at once; finished steps are skipped
ls <- run_kinos(ls, summary_map = TRUE)

# analyses (fast: seconds to a minute each)
ls <- model_daily(ls)             # daily snow of the model for every weather year (stored, compressed)
landscape_snow(ls)                # snow-covered share of the whole landscape per day; its timing and trends
climate_controls(ls)              # per pixel: winter vs spring, temperature vs snowfall control of melt-out
thermal_exposure(ls, "recon")     # degree days / radiation of the snow-free period; climate vs snow part
thermal_exposure(ls, "model")     # the same over all weather years
snow_continuity(ls)               # how continuous the snow cover is: continuous / intermittent / ephemeral
wind_climate(ls)                  # snow-season wind and drift: did it change during the study period?
terrain_predictors(ls)            # wind shelter, sky-view factor, distance to the sea for the sampled pixels
snow_drivers(ls, "typical")       # GAMs: which terrain factors explain typical snow (also "trend", "variability")
kinos_summary(ls)                 # summary/: key numbers, one pixel table, README of all outputs
p <- read_daily_snow(ls, "recon", 2020)  # daily snow probability, pixel x day of the hydrological year
r <- downscale_weather(ls, as.Date(c("2020-06-01", "2020-08-31")), fun = "mean")  # T and SW at 30 m
kn <- collect_summaries("<out_dir>")  # key numbers of many landscapes, long and wide

# driver analyses (optional; each reruns the fitted model with modified weather)
se <- snow_sensitivity(ls, dT = 1, dP = 0.10)         # response to warmth and to snowfall, control index
at <- attribute_trends(ls, period = c(1976, 2026))    # trends due to warming / precipitation change
ad <- annual_drivers(ls)                              # model-free cross-check: melt-out ~ snowfall + warmth
ls <- sensor_effects(ls)                              # TM / ETM+ / OLI-2 differences and what they could add to trends (in run_kinos())
```

Every output file, its variables, units and how to interpret them: [OUTPUTS.md](OUTPUTS.md).

| Output (in `<site>/kinos/`) | Contents | Read with |
|---|---|---|
| `summary/key_numbers.csv` | The main numbers, the same rows for every landscape | `collect_summaries()` |
| `summary/pixels.csv.gz` | One row per pixel with all its results | `read.csv()` |
| `summary/README.md` | What every output holds, with units | |
| `results/landscape_sca_daily.csv.gz` | Daily snow-covered area of the whole period (share, km2) with SE | `read.csv()` |
| `results/landscape_*.csv` | Landscape snow per year and month, trends | `read.csv()` |
| `results/annual_recon.csv.gz`, `annual_model.csv.gz` | Melt-out, onset and snow days per pixel and year | `read_annual()` |
| `results/pixel_trends.csv` | Per pixel: mean, trend and SE per metric and series; persistence class, survival trend | `read.csv()` |
| `results/maps/` | Annual maps (`<metric>_annual.tif`), trend maps (`trends_<first>_<last>.tif`), validation | `terra::rast()` |
| `results/maps/snow_summary.tif` | Decadal and 1991-2020 means, means of chosen years, trends (least squares and Theil-Sen) of 1951-, 1984-, 2000- and your period, year-to-year variability, climate controls, snow continuity, share of years without snow; layers listed in `snow_summary_layers.csv` | `terra::rast()` |
| `results/climate_controls_*`, `exposure_*`, `change_*` | The analyses | `read.csv()` |
| `results/treeline.csv`, `tundra.gpkg`, `tundra.tif` | Treeline and the tundra above it (with the treeline mask) | `sf::st_read()` |
| `results/drivers/` | Sensitivity, trend attribution, annual drivers | `read.csv()` |
| `results/diagnostics/` | Model skill (`model_cv.csv`, `model_skill.csv`, ...), tuning, removed scenes, sensor effects | `read.csv()` |
| `weather/daily.csv.gz` | ERA5-Land daily T, P, SW, dewpoint (Td) and VPD (kPa, daily mean of hourly values) | `read_weather()` |
| `geolocation.csv`, `pixels.rds` | Geolocation of the scenes (from snowman's check); the sampled pixels | `read_geolocation()`, `read_pixels()` |
| `features.rds`, `curves/`, `model/`, `daily/`, `obs.rds` | Working files: `clean_kinos(ls, "work")` removes them; `clean_kinos(ls, "final")` keeps only `summary/`, `results/`, `pixels.rds`, `kinos.rds` | |

## Which pixels are analysed

By default forest (ESA WorldCover trees), water, cropland and built-up land and a one-pixel buffer
around them are left out of the sample, the maps and the landscape snow-covered area:

```r
kinos_settings(forest_mask = "forest")    # default: all WorldCover forest left out
kinos_settings(forest_mask = "treeline")  # only the land below an elevational treeline left out (forest above
                                          # it kept); falls back to "forest" where no clear treeline is found
kinos_settings(forest_mask = "none")      # no forest mask (warning: kinos is not reliable under forest,
                                          # especially evergreen conifers)
kinos_settings(water_mask = FALSE)        # keep water (warning: not built or validated for lake and sea ice)
```

`find_treeline(ls)` estimates the treeline from WorldCover and the elevation, and accepts it only
when it is a climatically controlled line: a sharp transition with forest along most of it. Patchy
forest (plantations, remnants) gives "no climatically controlled treeline in the area", and nothing
is masked. The line follows the
hillside aspect and tilts gently across the landscape, and it is drawn conservatively (rather tundra
kept than lost). It writes `results/treeline.csv` and the tundra polygons to `results/tundra.gpkg`.

## Comparable trends

Trends are given as least-squares slopes (with autocorrelation-adjusted standard errors) and as
Theil-Sen slopes with the Mann-Kendall z, per decade. Melt-out and onset trends are given only where
they mean the same as elsewhere:

- the snow melts in at least 80 % of the years (where it survives the summer in up to 20 % of the
  years, the melt-out trend is a censored fit; more often, only snow-day and survival trends);
- a lasting snow season forms every year (else melt-out and onset are undefined in some years and
  their trends would rest on the snowy years: left out, `trends$max_absent`).

Only the trends are left out; means, changes and variability are kept. The layer `trend_mask` of the
summary map (and `trend_flag_<series>` per pixel) says which case a cell is: 0 comparable, 1 no snow
in some years, 2 snow survived the summer in up to 20 % of the years, 3 more often. `continuity_class`
and `thaw_flag` flag the cells where the snow comes and goes.

Snow-day trends are kept in both cases. Where the snow comes and goes over the winter
(`snow_continuity()` class intermittent or ephemeral), melt-out and onset are defined but weak:
compare snow days between such landscapes.

## Humidity

The weather includes the 2 m dewpoint by default (`dewpoint = TRUE`), and `weather/daily.csv.gz`
carries the daily dewpoint and vapour pressure deficit (`sat_vp()`, `vpd()`). The daily model can
use it: with `humidity = "auto"` (the default) the dewpoint memories and the vapour pressure deficit
are features whenever the weather has the dewpoint; `phase = "wetbulb"` splits rain and snow by an
approximate wet-bulb temperature (off by default). Compare `results/diagnostics/model_cv.csv` with
and without.

## What is reported, and what is left out

kinos reports a result only where the images or the model can carry it (`assess_reliability()`, run
by `reconstruct_snow()`; decisions in `results/diagnostics/reliability.csv`):

- **The daily model** is judged per metric against the reconstruction where the images pin the metric
  down (melt-out and onset where images bracket them within 20 days, snow days in the better-observed
  years): the yearly anomalies must correlate at least 0.7. Where they do, everything is kept, and the
  reconstruction is kept for every image year however few images it has (the images anchor the model,
  the model fills the gaps). Where they do not, the hindcast of that metric, its trends and the model
  runs (sensitivity, attribution, model exposure) are left out, and the reconstruction is kept only
  where images carry it: melt-out and onset where the images bracket them, snow days in years with at
  least 12 scenes, counted from where the image record becomes dense.
- **Onset and melt-out** are left out where most of the landscape (> 50 %) has no lasting snow season
  (`snow_continuity()` class ephemeral): snow days are the measure there.

Kilpisjarvi, Andoya and Adventdalen keep everything (model r 0.91-0.99). Kilimanjaro keeps snow days,
snow cover and their trends from 2008 on, from the images alone, and leaves out melt-out, onset and
the hindcast. `read_annual(ls, reliable = FALSE)` gives everything; the thresholds are the settings
`reliability` (`reliability = list(enabled = FALSE)` switches the rules off).

### How many images a year needs

`image_sensitivity(ls)` (optional, about a minute) reconstructs the five best-observed years again
from 1, 2, 4, 8 and 16 randomly chosen images (and from none: the model alone) on 400 sampled pixels,
and shows how far each year's landscape snow days, melt-out and onset land from the full-image values,
relative to their year-to-year variation. Where the model is good the curve starts low (Kilpisjarvi
0.13 with no images); where it is not, it shows how many images a year needs (Kilimanjaro: 0.59 with
none, 0.36 with 16). `results/diagnostics/image_sensitivity_years.csv` gives every image year the
snow-day error expected from its number of images.

Recent years have two to three times more images than the years before 1999. Where the model is biased
at a pixel, the images correct it more in recent years, which could look like a trend. With the years from
2013 thinned to the image numbers of 1984-1998, the landscape's trends change by less than 0.1
(melt-out) and about 0.25 (snow days) days per decade at Kilpisjarvi and by about 0.4 and 0.2 at
Kosciuszko: at most a fifth of their standard errors. Between the pixels of a landscape the image
numbers make 3-14 % of the variance of the trends. The test is `data-raw/image_number_trend.R` (run it
before `clean_kinos()`).

## Snow loss without warm air

The pixel snowpacks melt by degree days and, where it helps, also by sunshine and dry air below 0 °C
(`prepare_weather()` chooses how much per landscape; the choice is printed and kept in
`features.rds`). This matters at high tropical summits, where the air is below freezing on nearly
every day but snow still disappears within days; elsewhere degree days alone are usually kept.

## Updating the settings of a landscape

A landscape keeps the settings it was made with. To use new defaults of a group (here the weather
settings of the daily model) in an existing landscape, keeping its own source and other choices:

```r
ls <- update_settings(ls, "weather", keep = c("source", "dir", "vars"))   # prints what changed
run_kinos(ls, redo = c("features", "model", "reconstruction", "trends", "maps", "model_daily", "summary"))
```

For the rarely snowy cells, renew the pixel settings too (`update_settings(ls, c("weather", "pixels"))`,
keeping your own `n_random` with `keep`); that resamples the pixels, so rerun from `sample_pixels()`
(`redo = TRUE`).

## Conventions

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

Some Landsat scenes, mostly Tier 2 scenes of TM and Landsat 7, are off by up to several kilometres. Their
snow classifications still look plausible, because the snowman classifiers also use fixed predictors
of the place. `snowman::locate_landsat()` (version 0.3.0 or later) finds these scenes before the classification,
downloads them again at their true place and sets aside the few whose place cannot be found. kinos takes the
result over from the scene table: `check_geolocation()` writes it to `geolocation.csv`, and `prepare_observations()` does
so by itself. When snowman corrects scenes later, `run_kinos()` notices it and reads the observations again.

**Sites made with older versions of snowman** are still checked by kinos itself, from the raw images. It compares every
scene with a same-season Tier 1 reference (NDVI, NDSI and near-infrared patterns, over shifts of up to 12 pixels) and with
the illumination of the terrain at the scene's own sun position (up to 2.1 km). Scenes that are off are read from their
shifted pixels, and only scenes that match neither their place nor any other are left out. The new check of snowman places
more scenes, and more safely: at four test sites kinos' own check had used 32 displaced scenes at a wrong place and left
out 30 that can be placed. So run `locate_landsat()` and `classify_landsat()` at old sites too. kinos' own check
remains available with `check_geolocation(ls, source = "images", redo = TRUE)`; see its help page.

## Clean-up

kinos never deletes data on its own. When all work on a landscape is done (also with ruska),
`clean_kinos()` removes the parts you name. It first lists what would be removed:

```r
clean_kinos(ls, c("intermediate", "imagery"))                   # what would go, and how much
clean_kinos(ls, c("intermediate", "imagery"), dry_run = FALSE)  # remove it
clean_kinos(ls, "work", dry_run = FALSE)   # keep results/, summary/, weather/: steps can still be rerun from the weather
clean_kinos(ls, "final", dry_run = FALSE)  # keep only summary/, results/, pixels.rds, kinos.rds (15-20 MB)
```

| Option | Removes |
|---|---|
| `"intermediate"` | `features.rds`, `curves/` (rebuilt by the steps) |
| `"daily"` | `daily/` (daily probabilities; rebuilt by `reconstruct_snow()`, `model_daily()`) |
| `"models"` | `model/` (needed for projections, the driver analyses, `climate_controls()`, `map_summary()` controls) |
| `"observations"` | `obs.rds`, `scenes.rds` |
| `"work"` | all four above and the per-fold model spread |
| `"final"` | everything but the long-term results (also `weather/`, `geolocation.csv`); no step can be rerun |
| `"imagery"`, `"predictors"` | snowman's raw images and predictor rasters (needed by ruska and a reclassification) |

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
