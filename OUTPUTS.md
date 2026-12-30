# kinos outputs: files, variables and how to read them

This document describes the files kinos writes for one landscape, the variables in them and the
choices that matter when interpreting them. It covers the outputs meant for use; working files are
listed at the end.

All outputs of a landscape are in `<snowman_dir>/<site>/kinos/`:

| Folder | Holds | Keep long-term? |
|---|---|---|
| `summary/` | key numbers, one table of the sampled pixels, the yearly landscape snow cover, a README | yes |
| `results/` | all results: pixel and landscape tables, maps (`results/maps/`), driver analyses (`results/drivers/`), diagnostics (`results/diagnostics/`) | yes |
| `pixels.rds`, `kinos.rds` | the sampled pixels and the landscape's settings and state | yes (small; needed to read the results with the package) |
| everything else | working files: daily probabilities, models, observations, weather, features | optional (see [Working files](#working-files)) |

`clean_kinos(ls, "final")` keeps exactly the "yes" rows.

Contents:
1. [Conventions](#conventions)
2. [The summary folder](#the-summary-folder)
3. [Maps](#maps)
4. [Pixel tables](#pixel-tables)
5. [Landscape tables](#landscape-tables)
6. [Analyses of controls and consequences](#analyses-of-controls-and-consequences)
7. [Treeline](#treeline)
8. [Driver analyses](#driver-analyses-optional)
9. [Diagnostics](#diagnostics)
10. [Working files](#working-files)
11. [Which metric for which question](#which-metric-for-which-question)

---

## Conventions

### Snow metrics

Three snow metrics are defined per pixel and hydrological year from the daily snow probability `p`
(0-1). A day counts as snow-covered when `p >= 0.5`.

| Name | Meaning | Unit |
|---|---|---|
| `scd` | snow-covered days: the sum of the daily snow probabilities over the hydrological year (expected number of snow-covered days) | days |
| `sdd` | melt-out (snow disappearance date): the first day of the summer snow-free period | day of the hydrological year |
| `onset` | snow onset: the first day after the autumn snow-free period | day of the hydrological year |

The snow season is the period between the two snow-free periods that bracket it, so a winter thaw
does not split it. Snow events shorter than 10 days are ignored when finding it
(`metrics$min_run_days`).

Special values:

- **`sdd = 367`**: the snow survived the summer (no melt-out in that year).
- **`onset = 1`**: the year started snow-covered.
- **`sdd`, `onset` missing (`NA`)** with `scd` given: no lasting snow season formed in that year. The
  same applies throughout the *aseasonal* regime (see `results/diagnostics/season.csv`).

### Hydrological year

- A hydrological year starts on the first day of the month in `results/diagnostics/season.csv`
  (`hydro_start_month`). The month is detected from snowman's snow climatology: usually 9
  (September) in the northern hemisphere, 3 in the southern.
- Its name (`hyear`) is the calendar year in which it **ends**: `hyear` 2020 runs from 1 September
  2019 to 31 August 2020.
- `hday` is the day of the hydrological year (1 = its first day; 366 only in leap years).
- `sdd` and `onset` are in the same days. For a calendar date: `as.Date(sprintf("%d-%02d-01",
  hyear - 1, hydro_start_month)) + day - 1` (with a start month of 1, use `hyear` instead of
  `hyear - 1`).

### Series

Most results exist for up to three series:

| Series | Years | What it is |
|---|---|---|
| `recon` | Landsat years (from ~1984) | **Reconstruction**: the daily model anchored to the Landsat observations. The best estimate where images exist. |
| `model` | all weather years (ERA5-Land: from 1950/1951) | **Model only**: the daily snow model driven by weather alone, not anchored to images. Consistent through time, but less accurate in single years. |
| `combined` | all weather years | The reconstruction in the image years and, before them, the model series shifted per pixel by its mean difference to the reconstruction in the years both exist. There is no step where the images begin. Use it for long trends. |

Trends of `combined` over periods starting before ~1984 rest partly on the model; trends of `recon`
rest on the images only.

### Trends

- Trends are **per decade**.
- **Least-squares** trends (`_trend`) come with standard errors that allow for the lag-1
  autocorrelation of the years (`_se`): one value for all pixels of a landscape, series and metric.
- **Theil-Sen** slopes (`_sen`) are the median of all pairwise slopes between years, so single
  unusual years barely move them. They come with a 95 % rank interval (`_sen_lo`, `_sen_hi`) and the
  Mann-Kendall z (`_mk_z`; |z| > 1.96 is significant at 5 %), both with the same allowance.
- Where the two trend types differ much, a few years drive the least-squares trend.

### When melt-out and onset trends are comparable

Melt-out and onset trends mean the same as elsewhere only where the snow both forms and melts every
year. kinos therefore leaves them out, flagged, in two cases:

| Case | Flag code | Melt-out trend | Onset trend | Snow-day trend |
|---|---|---|---|---|
| snow forms and melts every year | 0 | least squares | given | given |
| no lasting snow season in some years | 1 | left out | left out | given |
| snow survives the summer in up to 20 % of the years ("occasional") | 2 | censored (Tobit) regression | given | given |
| snow survives in 20-80 % of the years ("frequent") | 3 | left out | left out | given |
| snow survives in 80 % of the years or more ("perennial") | 3 | left out | left out | left out |

- The codes are `trend_flag_<series>` per pixel and the layer `trend_mask` of the summary map.
- Survival trends are given wherever the snow survived in some year.
- A year without snow counts as few or no snow days, not as missing, so snow-day trends stay
  comparable everywhere.
- Settings: `trends$max_absent` (years without a lasting season allowed, default 0) and
  `trends$persistence` (the 20 % and 80 % class limits).

### Snow continuity

Where the snow comes and goes over the winter (maritime, low-elevation landscapes), melt-out and
onset are set by single snowfalls and are weak measures. Snow days are then the robust measure.
`snow_continuity()` flags this per pixel and for the landscape (see
[Snow continuity](#snow-continuity)).

### Pixels, weights and coordinates

- **Sampled pixels.** kinos reconstructs the daily snow of a stratified random sample of 30 m pixels
  (`n_random`, default 1000, plus optional study points). Their id is `pix`.
- **Strata** are classes of elevation x snow-cover duration x northness, plus a separate stratum for
  the latest-melting tail.
- **Weights.** Because rare strata are over-sampled, landscape means must be weighted:
  - `design_w`: the number of valid 30 m cells a pixel stands for (in `pixels.rds`, `pixel_trends.csv`
    and `summary/pixels.csv.gz`);
  - `weight`: the same weights normalised to sum to 1 (in the analysis tables).

  Use either in `weighted.mean()`. Study points have weight 0.
- **Coordinates.** `x`, `y` are in the coordinate system of the landscape (snowman's UTM zone);
  `lon`, `lat` are WGS84.
- **Analysed area.** Excluded land is not sampled or mapped:
  - forest (WorldCover trees, or the land below a treeline with `forest_mask = "treeline"`);
  - water (`water_mask`);
  - cropland and built-up land;
  - a one-pixel buffer around all of these;
  - glaciers.

### Missing values

`NA` in CSV files, `NaN`/no-data in GeoTIFFs. A trend is `NA` where it is not comparable (see above)
or where fewer than 8 years exist.

---

## The summary folder

`summary/` is the place to start, and the place to collect results across landscapes from.

### `summary/key_numbers.csv`

One row per number, in the same long layout for every landscape. `collect_summaries(dirs)` stacks
many landscapes; with `wide = TRUE` it also gives one row per landscape.

| Column | Meaning |
|---|---|
| `site` | landscape name |
| `section` | group (see below) |
| `metric` | name of the number |
| `value` | the number |
| `unit` | its unit |
| `series` | `recon`, `model`, `combined` or empty |
| `first`, `last` | period (hydrological years), where it applies |
| `description` | short explanation, where the name is not enough |

Sections and their main numbers:

**`landscape`: the landscape itself**
- `latitude`, `longitude`, `area` (km²), `analysed_area` (km² after the masks).
- `mean_elevation`, `elevation_p05`, `elevation_p95`.
- `n_pixels`, `n_scenes`, `hydro_year_start_month`, `forest_mask`, `water_mask`.
- `treeline_detected`, and `treeline_status`: 1 climatic treeline, 2 forest but no climatic
  treeline, 3 no forest.
- With a climatic treeline only: `treeline_elevation`, `treeline_north_minus_south` (m).

**`model`: skill of the daily model**
- `brier_oof`: out-of-fold Brier score of the daily snow probability.
- `skill_oof`: Brier skill score against a baseline that knows the pixel's normal season but not the
  weather (0 = no better, 1 = perfect).

**`landscape_snow`: whole-landscape snow cover** (see `landscape_annual.csv` below)
- Mean and trend (least squares with its standard error `_trend_se`, `_sen` Theil-Sen) of `snow_days`, `melt90`, `melt50`, `melt10`,
  `onset50` and `min_cover`.
- Monthly cover (`cover_<Mon>_mean`, `_trend`).
- `sca_daily_first_year`, and the mean standard error of the daily snow-covered share
  (`sca_se_recon_mean`, `sca_se_model_mean`).

**`pixel_trends`: pixel trends** (design-weighted over the comparable pixels)
- Per metric (`sdd`, `onset`, `scd`): `_mean`, `_trend`, `_trend_p10`, `_trend_p90` (spread among
  pixels), `_sen`, and `_trend_se`: the standard error of the landscape mean trend, from the
  year-to-year scatter of the landscape means (pixels share the weather, so averaging them does not
  make a trend more certain). Use it to weight landscapes in a synthesis.
- `_mk_share_neg`, `_mk_share_pos`: share of the landscape with a significant decrease or increase
  (Mann-Kendall).
- `timing_trend_share`: share of the landscape with comparable melt-out trends.
- `no_snow_some_years_share`: share of the landscape without a lasting snow season in some years.

**`reliability`: how far the outputs can be trusted** (see [Diagnostics](#diagnostics))
- `<metric>_model_r`, `<metric>_image_r`: yearly anomalies of the out-of-fold model against the
  image-pinned reconstruction and against the images alone (a much lower `image_r`, as is common for the
  onset, means that the skill rests on the model itself); `<metric>_reported`: 2 all series, 1
  reconstruction where images carry it, 0 left out.
- `<metric>_images_minus_model_trend` (`_se`): trend of the reconstruction minus that of the
  out-of-fold model over the image years; `<metric>_sensor_trend` (`_se`): what differences between
  the sensors' snow labels could add to the trend.

**`climate_controls`: what controls the year-to-year melt-out** (see
[Climate controls](#climate-controls-of-melt-out))
- `r2`: explained year-to-year variance; `r2_adj`: the same adjusted for the four predictors (use this one
  to compare series and landscapes: unadjusted, four predictors explain about a tenth of 43 years and nearly
  a third of 15 years by chance).
- Shares of the explained variance: `winter_share` (accumulation period vs melt period),
  `temperature_share`, `precipitation_share`, `radiation_share`.
- `sdd_trend`, and the part of it explained by the weather trends (`explained_trend`, `contrib_*`).
- The weather trends themselves (`trend_*`).
- `*_vs_elevation`, `*_vs_mean_scd`: how the shares change across the landscape.
- `r2_images`, `winter_share_images`, `temperature_share_images`: the same from melt-out dates of the
  images alone.

**`continuity`: how continuous the snow cover is** (see [Snow continuity](#snow-continuity))
- `cont`, `thaws`, `thaw_days`, `out_share`, `no_season`.
- `class`: 1 continuous, 2 intermittent, 3 ephemeral.
- Class shares, and the trend of the continuity.

**`thermal_exposure`: heat and radiation of the snow-free period** (see
[Thermal exposure](#thermal-exposure-heat-of-the-snow-free-period))
- Means and trends of the snow-free degree days and radiation.
- The trend split into its climate part, snow part and their interaction.

**`wind`: the snow-season wind and its change** (see [Snow-season wind](#snow-season-wind))
- `drift_from`, `drift_steadiness`: where the drifting wind of the image years comes from, and how steadily.
- `changed`: 1 if the wind of the years before the images differs clearly from the image years (the
  reason in `description`): then the model hindcast of those years should be read with more care.
- `drift_direction_turn_deg`, `mean_speed_diff_ms`, `drift_potential_ratio`: image years vs years before.
- `mean_speed_trend_rel`, `dp_trend_rel`: relative trends per decade over all weather years.

**`snow_drivers`: which terrain factors explain the snow** (see
[What explains the snow](#what-explains-the-spatial-pattern-of-snow-and-its-change))
- `<metric>_<response>_cv_r2`: spatial-block cross-validated R² of the terrain GAM.
- `<metric>_<response>_top_unique_dev`: deviance explained by the strongest predictor alone beyond
  the others (its name and shape in `description`).

### `summary/pixels.csv.gz`

One row per sampled pixel. It gathers the pixel's position, terrain and all pixel-level results, so
that a single table can be analysed or mapped.

**Position and terrain:**

| Column | Meaning | Unit |
|---|---|---|
| `pix` | pixel id | |
| `type` | `random` or `study` (study point) | |
| `point_id` | id of the study point | |
| `x`, `y` | cell centre, landscape coordinate system | m |
| `lon`, `lat` | cell centre, WGS84 | deg |
| `elev` | elevation | m |
| `slope` | slope | degrees |
| `northness`, `eastness` | cos(aspect) x sin(slope), sin(aspect) x sin(slope): -1 to 1, 0 on flat ground | |
| `rad_may` | late-spring clear-sky radiation relative to flat ground (direct beam on the slope + 25 % diffuse) | ratio |
| `tpi_s`, `tpi_l` | topographic position: elevation minus the mean within ~150 m (5x5 cells) and ~1 km (33x33 cells). Positive on ridges, negative in hollows | m |

**Snow context and sampling:**

| Column | Meaning | Unit |
|---|---|---|
| `scd_snowman` | snowman's snow-cover duration from the OLI images (the stratification variable) | days |
| `esalc` | ESA WorldCover class / 10: 1 trees, 2 shrubs, 3 grassland, 4 cropland, 5 built-up, 6 bare, 7 snow and ice, 8 water, 9 wetland, 10 moss and lichen | |
| `stratum` | sampling stratum | |
| `cluster` | cluster of similar nearby pixels (they share year anomalies in the reconstruction) | |
| `design_w` | design weight (cells represented) | cells |

**Results, each with a prefix:**
- no prefix: all columns of `results/pixel_trends.csv` (see [Pixel trends](#resultspixel_trendscsv));
- `cc_`: climate controls (`results/climate_controls_pixels.csv`);
- `exp_recon_`, `exp_model_`: thermal exposure (`results/exposure_pixels_<series>.csv`);
- `wind_shelter`, `sky_view`, `log_dist_sea`, `variability_<metric>`: terrain predictors and
  year-to-year variability of the driver analysis (`results/drivers/snow_drivers_pixels.csv`);
- `cont_`: snow continuity (`results/continuity_pixels_recon.csv`), e.g. `cont_class`,
  `cont_thaw_flag`.

### `summary/landscape_annual.csv`

The same as `results/landscape_annual.csv`; see [Landscape tables](#landscape-tables).

### `summary/README.md`

A short guide to the landscape's folder, written by `kinos_summary()`.

---

## Maps

All maps are GeoTIFFs on the 30 m grid of the landscape (snowman's grid and coordinate system).
Cells outside the analysed area are no-data.

### `results/maps/snow_summary.tif`: the one-file summary map

Written by `map_summary()`. Each layer is described, with its unit and period, in
`results/maps/snow_summary_layers.csv` (columns `layer`, `description`, `unit`, `first`, `last`).
The layers with the default arguments:

**Area and means**

| Layer | Meaning | Unit |
|---|---|---|
| `analysed` | 1 where the landscape is mapped | |
| `<metric>_mean_<decade>s` | mean of the decade, e.g. `scd_mean_1980s` (decades with at least 5 years; the last decade may be incomplete: see `first`/`last`) | days / day of hyear |
| `<metric>_mean_1991_2020` | mean over the 1991-2020 normal period (argument `normal`) | as above |
| `<metric>_change_<decade>s` | mean of the last full decade minus the normal-period mean | days |
| `<metric>_mean_selected` | mean over the years given in `years` | as above |

`<metric>` is `scd`, `sdd` or `onset`. The `sdd` means include 367 for years in which the snow
survived. Means are given everywhere, including cells without snow in some years; there `sdd` and
`onset` rest on the mapped values of the snowy years.

**Persistence and comparability**

| Layer | Meaning | Unit |
|---|---|---|
| `persistence` | snow persistence class over the longest trend period: 1 seasonal, 2 occasional, 3 frequent, 4 perennial | class |
| `survive_share` | share of years with snow surviving the summer | 0-1 |
| `absent_share` | share of years without a lasting snow season | 0-1 |
| `trend_mask` | comparability of melt-out and onset trends (longest period): 0 comparable, 1 no lasting snow in some years, 2 occasional summer survival (censored melt-out trend), 3 frequent or perennial snow | class |

**Trends**

| Layer | Meaning | Unit |
|---|---|---|
| `<metric>_trend_<first>_<last>` | least-squares trend over the period (by default 1951, 1984 and 2000 to the last year, and the period given in `period`) | days/decade |
| `<metric>_sen_<first>_<last>` | Theil-Sen trend over the same periods (with `sen = TRUE`, the default) | days/decade |

Each `sdd` and `onset` trend layer is left out where its own period has flag 1 or 3. That is why a
cell with `trend_mask` 1 (from 1951) can still have a 1984-2026 melt-out trend: it had snow every
year since 1984. Snow-day trends are kept everywhere except under perennial snow.

**Variability and climate controls**

| Layer | Meaning | Unit |
|---|---|---|
| `sdd_iav_<first>_<last>` | year-to-year variability of melt-out: SD of the detrended series (cells where the snow melted every year) | days |
| `scd_iav_<first>_<last>` | the same for snow-covered days | days |
| `ctrl_r2` | share of the year-to-year melt-out variance explained by the four weather variables | 0-1 |
| `ctrl_winter_share` | part of the explained variance due to the accumulation period (snowfall and temperature of the winter) rather than the melt period | 0-1 |
| `ctrl_temperature_share` | part due to temperature (winter temperature and melt-period warmth) | 0-1 |
| `ctrl_precipitation_share` | part due to winter snowfall | 0-1 |
| `ctrl_temp_vs_precip` | temperature / (temperature + snowfall) share: above 0.5 the cell responds more to temperature than to snowfall | 0-1 |

The `ctrl_` layers come from regressions in groups of cells of similar elevation and mean melt-out
timing (see `map_summary()`). They need the fitted model folder (`model/`).

**Continuity** (when `snow_continuity()` has run)

| Layer | Meaning | Unit |
|---|---|---|
| `continuity` | snow-covered share of the snow season (onset to melt-out), mean over the image years | 0-1 |
| `continuity_thaws` | snow-free spells of at least 3 days inside the season, per season | count |
| `continuity_outside` | share of the snow days falling outside the season (early or late snowfalls that melted) | 0-1 |
| `continuity_class` | 1 continuous, 2 intermittent, 3 ephemeral | class |
| `thaw_flag` | 1 where the season has on average one thaw or more | 0/1 |

### `results/maps/<metric>_annual.tif`

Annual maps of `scd`, `sdd` and `onset`, one layer per hydrological year (layer names are the years,
e.g. `"1990"`). They are written by `map_snow()` from the `combined` series of the sampled pixels,
mapped to every cell with LightGBM on static predictors (terrain, snowman snow-cover duration, land
cover, position, distance to the sea). `sdd` 367 = snow survived.

The annual maps give a melt-out and onset in every year, also where a cell had no lasting snow
season in that year. Use `absent_share` or `trend_mask` to find such cells.

### `results/maps/trends_<first>_<last>.tif`

Written by `map_trends(ls, period)` for one period:
- `persistence`, `survive_share`, `absent_share`;
- `sdd_trend`, `onset_trend`, `scd_trend` (least squares, days/decade);
- `sdd_sen`, `onset_sen`, `scd_sen` (Theil-Sen).

Masked as in the summary map. `map_summary()` contains the same trends for several periods.

### `results/maps/continuity_recon.tif`

From `snow_continuity()`: layers `cont`, `thaws`, `out_share` and `class` (1 continuous, 2
intermittent, 3 ephemeral), mapped from the pixel means. The summary map has them as `continuity*`.

### `results/maps/validation.csv`, `results/maps/lowrank_components.csv`

- `validation.csv` (from `validate_maps()`): accuracy of the maps for left-out pixels (RMSE of
  annual values, anomalies and trends, by method).
- `lowrank_components.csv`: the yearly scores of the principal patterns, with `maps$method =
  "lowrank"`.

---

## Pixel tables

### `results/annual_recon.csv.gz`, `results/annual_model.csv.gz`

The annual snow metrics of every sampled pixel and year: the basic data behind the trends.

| Column | Meaning |
|---|---|
| `pix`, `hyear` | pixel and hydrological year |
| `sdd`, `onset`, `scd` | melt-out, onset, snow-covered days (see [Conventions](#snow-metrics)) |
| `sdd_model`, `scd_model` | (recon only) the model's out-of-fold values of the same year, for comparison |
| `sdd_sd`, `onset_sd`, `scd_sd` | (recon only, with the setting `assim$n_samples`) uncertainty: SD over posterior draws |

`annual_recon` covers the years with images. `annual_model` covers all weather years: out-of-fold
in the image years, the model trained on all years elsewhere. Use `read_annual(ls, "combined")`
for the combined series; it adds `source` (`recon` or `model`).

### `results/pixel_trends.csv`

One row per sampled pixel. Columns `pix`, `x`, `y`, `lon`, `lat`, `elev`, `design_w`, then per
series `<s>` (`model`, `recon`, `combined`):

**Persistence and comparability**

| Column | Meaning | Unit |
|---|---|---|
| `survive_<s>_share` | share of years with snow surviving the summer | 0-1 |
| `persistence_<s>` | `seasonal`, `occasional`, `frequent`, `perennial` | |
| `survive_<s>_trend`, `survive_<s>_p` | trend of the survival probability (logistic regression; average marginal effect) and its p-value | percentage points/decade |
| `absent_<s>_share` | share of years without a lasting snow season | 0-1 |
| `trend_flag_<s>` | 0 comparable, 1 no lasting snow in some years, 2 occasional survival, 3 frequent or perennial | |

**Per metric `<m>` (`sdd`, `onset`, `scd`)**

| Column | Meaning | Unit |
|---|---|---|
| `<m>_<s>_mean` | mean over the period | days / day of hyear |
| `<m>_<s>_trend`, `<m>_<s>_se` | least-squares trend and its AR(1)-adjusted standard error | days/decade |
| `<m>_<s>_usable` | TRUE where the trend is comparable (else the trend columns are NA) | |
| `<m>_<s>_sen`, `_sen_lo`, `_sen_hi` | Theil-Sen trend and its 95 % interval | days/decade |
| `<m>_<s>_mk_z` | Mann-Kendall z | |
| `sdd_<s>_method` | how the melt-out trend was fitted: `ols`, `censored` (Tobit, for occasional survival), `persistent` (none: frequent or perennial snow), `failed` | |

Default periods: the full period of each series (argument `periods` of `snow_trends()`, or the
setting `trends$periods`; e.g. `list(combined = c(1976, 2026))`).

### `results/continuity_pixels_recon.csv`

One row per pixel, means over the image years (`snow_continuity()`):

| Column | Meaning | Unit |
|---|---|---|
| `pix`, `x`, `y`, `elev`, `weight` | pixel, position, normalised weight | |
| `n_years` | years used | |
| `cont` | snow-covered share of the snow season (mean daily snow probability from onset to melt-out) | 0-1 |
| `thaws` | snow-free spells (p < 0.5) of at least 3 days inside the season, per season | count |
| `thaw_days` | snow-free days inside the season | days |
| `out_share` | share of the year's snow days outside the season | 0-1 |
| `no_season` | share of years without a lasting snow season | 0-1 |
| `class` | `continuous` (cont >= 0.9, under 1 thaw per season, at most 20 % of snow days outside), `intermittent` (cont >= 0.7, otherwise not continuous), `ephemeral` (cont < 0.7, or no lasting season in half of the years) | |
| `thaw_flag` | 1 where `thaws` >= 1 | 0/1 |

The thresholds are the setting `metrics$continuity`. `results/continuity_annual_recon.csv.gz` has
the same metrics per pixel and year (with `onset` and `sdd`).

---

## Landscape tables

These describe the landscape as a whole, without single pixels. They estimate the snow-covered
**share of the analysed area**: the design-weighted mean of the sampled pixels' daily probabilities.

### `results/landscape_sca_daily.csv.gz`: daily snow-covered area, whole period

| Column | Meaning | Unit |
|---|---|---|
| `date`, `hyear`, `hday` | calendar date, hydrological year, day of the hydrological year | |
| `source` | `recon` (image years) or `model` (before them) | |
| `sca` | snow-covered share of the analysed area | 0-1 |
| `se` | its standard error | 0-1 |
| `sca_model`, `sca_recon` | the two series as they are (`sca_model` not shifted) | 0-1 |
| `sca_km2`, `se_km2` | the same in km² of the analysed area | km² |

- In the model years, `sca` is the model shifted by the mean difference reconstruction - model of
  the same day of the year (overlap years, smoothed over 31 days).
- `se` is the sampling error of the stratified sample. In the model years it also includes the
  model's error (SD of reconstruction - shifted model over the overlap years).
- The uncertainty of the reconstruction itself is not included.

### `results/landscape_annual.csv`

Per `series` and `hyear`:

| Column | Meaning | Unit |
|---|---|---|
| `snow_days` | the landscape's mean number of snow-covered days (= snow-covered area x days / area) | days |
| `melt90`, `melt50`, `melt10` | first day from day 123 of the hydrological year on which the snow-covered share (7-day running mean) falls below 90, 50 and 10 %: start, middle and end of the landscape's melt | day of hyear |
| `onset50` | first day of the hydrological year (up to day 182) on which the share reaches 50 % | day of hyear |
| `min_cover` | smallest share of the year (snow left at the end of summer) | 0-1 |

Where the snow comes and goes over the winter, the `melt` days can fall in mid-winter thaws. Check
the continuity class before reading them as spring melt.

### `results/landscape_monthly.csv`

`series`, `hyear`, `month` (calendar month, 1-12) and `cover`, the mean snow-covered share of that
month.

### `results/landscape_trends.csv`

Per `series` and `metric` (those of `landscape_annual.csv` and `cover_<Mon>`):

| Column | Meaning |
|---|---|
| `first`, `last`, `n_years` | the period |
| `mean` | mean over the period |
| `trend_per_decade`, `se` | least-squares trend and AR(1)-adjusted SE |
| `sen_per_decade`, `sen_lo`, `sen_hi`, `mk_z` | Theil-Sen trend, 95 % interval, Mann-Kendall z |
| `unit` | `days` or `share` |

### Snow continuity

From `snow_continuity()`:

- `results/continuity_landscape_recon.csv`: per `hyear`, the design-weighted means `cont`, `thaws`,
  `thaw_days`, `out_share`, `no_season`.
- `results/continuity_summary_recon.csv`, one row:
  - the means;
  - `class` of the landscape (the pixel rules applied to the means);
  - `share_continuous`, `share_intermittent`, `share_ephemeral`;
  - `cont_trend` (± `cont_trend_se`), `cont_sen`, `cont_mk_z`: trend of the yearly continuity, share
    per decade;
  - `thaws_trend`, `thaws_sen`: trend of the thaws per season, per decade.

---

## Analyses of controls and consequences

### Climate controls of melt-out

`climate_controls()` regresses each pixel's year-to-year melt-out on four weather variables at the
pixel's elevation. Their windows are set by the pixel's mean melt-out day `m`:

| Variable | Window | Unit |
|---|---|---|
| `acc_snowfall` | snowfall from the start of the hydrological year to `m - 60` days | mm |
| `acc_temperature` | mean air temperature over the same window | °C |
| `melt_warmth` | positive degree days over the 60 days before `m` | degree days |
| `melt_radiation` | mean shortwave radiation over the same 60 days | W m⁻² |

Image years only (`recon`) by default. Years in which the snow survived are left out; pixels where
it survived in over 20 % of the years are not analysed. A pixel needs 15 years with a melt-out, and
the landscape 30 such pixels: with less, as in the short records of Sentinel-2, the analysis is left out
with a message.

**`results/climate_controls_pixels.csv`**, per pixel:

| Column | Meaning | Unit |
|---|---|---|
| `n_years`, `mean_sdd`, `mean_scd`, `elevation`, `weight`, `cluster` | context | |
| `r2` | explained year-to-year variance of melt-out | 0-1 |
| `r2_adj` | the same, adjusted for the number of predictors and years (can be slightly negative) | |
| `b_<var>` | effect of one SD of the variable | days of melt-out |
| `u_<var>` | effect per unit (mm, °C, degree day, W m⁻²) | days per unit |
| `share_<var>` | Shapley (LMG) share of R² due to the variable (the four sum to R²) | 0-1 |
| `winter_share`, `spring_share` | accumulation period vs melt period, as fractions of R² (sum to 1) | 0-1 |
| `temperature_share`, `precipitation_share`, `radiation_share` | by kind of variable, as fractions of R² | 0-1 |
| `sdd_trend` | melt-out trend | days/decade |
| `contrib_<var>` | melt-out trend explained by the variable's trend (`u_<var>` x its trend) | days/decade |
| `explained_trend` | sum of the contributions | days/decade |

Other files:
- `results/climate_controls_relations.csv`: how the shares and contributions vary across pixels
  with elevation, mean snow, slope, northness, eastness, topographic position and the radiation
  index. `coef_per_sd` is a design-weighted regression on standardised predictors, with robust SE
  (`se`), `p` and `partial_r2`.
- `results/climate_controls_bins.csv`: the same summaries by quintiles of mean snow-cover duration
  and of elevation.
- `results/climate_controls_summary.csv`: landscape means, incl. the weather trends (`trend_<var>`,
  per decade).

- `results/climate_controls_*_images.csv`: the same analysis with melt-out dates from the images alone
  (`climate_controls(ls, "images")`: the middle between the last snowy and the first snow-free image,
  at most 20 days apart). The daily model, which was fitted to the weather, has no part in them; if the
  shares and coefficients agree with the main files, the controls are not an echo of the model.

Interpretation: `ctrl_winter_share` high means the melt-out of the pixel varies with how much snow
accumulated; low means it varies with spring warmth. An `explained_trend` much smaller than
`sdd_trend` means the melt-out trend is not explained by trends in these four variables.

### Thermal exposure: heat of the snow-free period

`thermal_exposure(ls, series)` combines the daily weather downscaled to the pixel (temperature by
lapse rate; radiation by slope and aspect) with the daily snow probability `p`. Per pixel and year
(`results/exposure_annual_<series>.csv.gz`):

| Column | Meaning | Unit |
|---|---|---|
| `gdd_free` | degree days above 0 °C on snow-free days, `sum((1 - p) x max(T, 0))` | degree days |
| `gdd_all` | all degree days above 0 °C | degree days |
| `sw_free` | shortwave radiation reaching snow-free ground, `sum((1 - p) x SW)` | MJ m⁻² |
| `free_days` | snow-free days | days |

**`results/exposure_pixels_<series>.csv`**, per pixel:
- `mean_*`: means of the yearly values.
- `trend_*`: their trends, per decade.
- `se_gdd_free`: SE of the `gdd_free` trend.
- The `gdd_free` and `sw_free` trends split into three parts that sum to the trend:
  - `_climate`: the trend with the pixel's mean snow calendar held fixed (warmer days on the usually
    snow-free days);
  - `_snow`: the trend with the mean daily climate held fixed (more of the usual warm days
    snow-free, because of earlier melt or later onset). This is the warming exposure added by the
    change of the snow itself;
  - `_interaction`: the rest.

Other files:
- `results/exposure_bins_<series>.csv`: the same by quintiles of mean snow and elevation.
- `results/exposure_summary_<series>.csv`: landscape means. `snow_part_per_free_day` is the
  cross-pixel slope of the snow part on the trend of snow-free days: degree days gained per extra
  snow-free day.

### Snow-season wind

`get_weather()` also downloads the ERA5-Land 10 m wind (u, v), hourly, and keeps per day the mean
wind, the mean speed and the drift potential: the mean of the wind vector times
max(0, speed - 5 m/s)^3 / speed, so only winds that can move snow count, and strong winds count much
more. `wind_climate()` uses the days with a mean temperature below 0 °C at the pixels' median
elevation (the snow-accumulation days) and writes to `results/wind/`:
- `wind_annual.csv`: per hydrological year `drift_days`, `mean_speed` (m/s), `dp` (drift potential,
  m³/s³ summed over the drift days), `rdp` (its resultant), `drift_u`, `drift_v`, `drift_from` (deg,
  the direction the drifting wind comes from), `steadiness` (rdp / dp, 1 = one direction),
  `wind_from` (mean wind).
- `wind_rose.csv`: share of drift potential from 16 sectors (`from_deg`), for the image years, the
  years before them and all years. The image-year rose weights the wind shelter.
- `wind_change.csv`: image years against the years before them: turn of the drift direction (deg),
  difference of mean speed (m/s) and ratio of drift potential, with bootstrap 95 % intervals over years.
- `wind_trends.csv`: OLS and Sen trends per decade of speed, drift potential, its components and drift days.
- `wind_summary.csv`: `changed` and `reason` (a turn over 20°, a drift potential ratio beyond 1.25 or
  below 0.8, each with an interval excluding no change, or a mean-speed trend over 3 % per decade with
  |z| > 2), `prevailing_drift_from`, `steadiness`.

### What explains the spatial pattern of snow and its change

`terrain_predictors()` adds, for the sampled pixels, `results/terrain_predictors.csv`:
- `wind_shelter`: Winstral's Sx, the largest upwind horizon angle within 300 m (deg; positive in
  lee, negative on exposed crests), per 22.5° sector and weighted by the drift rose of the image years
  (`shelter_weighted` FALSE: no wind, all directions equal).
- `sky_view`: sky-view factor, 1 - mean sin(horizon angle) over 16 directions within 1 km.
  `edge_share` is the share of those rays cut by the raster edge.
- `log_dist_sea`: log10(distance to the sea + 30 m). Sea: water patches of at least
  `maps$sea_min_km2` or touching the edge, at most `observations$shore_max_water_elev` above sea level.

`snow_drivers(ls, response)` fits per metric (melt-out `sdd`, `onset`, `scd`, and for `"typical"` the
continuity `cont`) a GAM (mgcv `bam`, thin-plate splines, k = 6) of the sampled pixels on, in this priority order,
elevation, distance to the sea, radiation, wind shelter, sky view, slope, eastness, and tpi at 1 km and
150 m, after a screen that leaves out predictors that earlier ones describe (spline R² > 0.7 for a pair,
> 0.9 jointly). Responses: `"typical"` (the pixel mean), `"trend"` (OLS trend, weighted by 1/(SE² +
tau²); only pixels with comparable seasons), `"sen"` (Sen slope) and `"variability"` (SD of the
detrended years, years of survival left out). For change, the pixel's typical value is a predictor too,
right after elevation. Files in `results/drivers/`:
- `snow_drivers_<response>_fit.csv`: n, deviance explained, adjusted R², spatial-block
  cross-validated R² (1 km blocks, 5 folds) of the full model, without a location smooth and with
  location alone.
- `snow_drivers_<response>_importance.csv`: per predictor `unique_dev` (deviance lost when it is
  left out), `alone_dev` (explained alone), edf, p and the shape of its effect.
- `snow_drivers_<response>_shapes.csv`: partial effects (2–98 % range of the predictor, others at their
  median) and marginal means in 10 bins, with 95 % bands (`lo`, `hi`). Bands and p values come from the
  1 km blocks, as neighbouring pixels are alike.
- `snow_drivers_<response>_screening.csv`: which predictors were kept and why not.
- `snow_drivers_pixels.csv`: predictors and responses per pixel.
- `figures/snow_drivers_<response>_<metric>.png`: the partial effects, strongest first.

---

## Treeline

`find_treeline()` writes `results/treeline.csv`, one row:

| Column | Meaning |
|---|---|
| `detected` | TRUE when a climatically controlled treeline was found |
| `status` | `climatic treeline`, `no climatic treeline` (forest, but patchy or diffuse), `no forest` |
| `reason` | why not |
| `lowland_share` | forest share of the most forested 50 m elevation band (the lowland level of the fitted curve) |
| `z_mean`, `z_flat`, `z_north`, `z_south`, `z_east`, `z_west` | treeline elevation on average over the landscape, on flat ground, and on ~15° slopes facing each way (northness or eastness ±0.25), at the landscape centre (m) |
| `width_m` | width of the forest-tundra transition (10-90 % of the fitted curve, m) |
| `belt_coverage`, `belt_ratio` | share of the belt just below the line with forest nearby, and its forest share relative to the lowland (the climatic-treeline tests) |
| `forest_share_beyond`, `tundra_share` | forest share above the transition; share of the land above the line |
| `r2`, `block_support`, fitted coefficients | fit and consistency |

With a detected line:
- `results/tundra.gpkg`: tundra polygons above the line (field `area_km2`);
- `results/tundra.tif`: the same as a raster.

---

## Driver analyses (optional)

In `results/drivers/`, per pixel (`pix`, `x`, `y`, `elev`, `design_w`):

- **`sensitivity.csv`** (`snow_sensitivity()`): the response of each metric to +1 °C in spring and
  summer (`<m>_warm`) and to +10 % winter precipitation (`<m>_wet`), in days. `<m>_base` is the
  unperturbed value. `control` (0-1) says how much more the pixel responds to warmth than to
  snowfall.
- **`attribution_<first>_<last>.csv`** (`attribute_trends()`): the trend of each metric with actual
  weather (`<m>_actual`), with the temperature trend removed (`_no_T`), the precipitation trend
  removed (`_no_P`), or both (`_no_TP`). `_due_T` and `_due_P` are the parts due to each (days per
  decade).
  - `weather_trends_<first>_<last>.csv`: the monthly temperature (°C) and precipitation (%) trends
    per decade.
- **`annual_drivers.csv`** (`annual_drivers()`): a model-free check. Per pixel, melt-out regressed
  on winter snowfall and spring warmth: `b_snow`, `b_warmth` (days per SD), `se_*`, `r2`,
  `snow_share`, and pooled coefficients.

These use the daily model, so they say what the model has learned from the weather.

---

## Diagnostics

In `results/diagnostics/`, for checking the run:

| File | Holds |
|---|---|
| `season.csv` | season regime (`seasonal`/`aseasonal`), `hydro_start_month` and how it was found |
| `model_cv.csv` | out-of-fold Brier score and skill of the daily model per year block |
| `model_skill.csv` | the same per season (onset, melt) and melt-timing class of the pixels |
| `reliability.csv` | what is reported (`assess_reliability()`): per metric the out-of-fold model's skill against the image-pinned reconstruction (`model_r`, `eval_years`, `model_mae`) and against the images alone (`image_r`, `image_mae`: the middle of the melt or onset bracket, in which the model has no part), `model_ok`, `season_ok` and the reason |
| `reliability_years.csv` | per image year: usable scenes, whether its snow days count when the model is not reliable (`scd_ok`), share of pixels whose melt and onset the images bracket |
| `reliability_pixel_years.csv.gz` | per pixel and year: the image brackets of the melt and the onset (`melt_bracket`, `onset_bracket`, days; their middle `melt_mid`, `onset_mid`, day of the hydrological year) and whether they are tight enough (`sdd_ok`, `onset_ok`) |
| `image_sensitivity.csv`, `image_sensitivity_draws.csv`, `image_sensitivity_years.csv`, `image_sensitivity.png` | `image_sensitivity()` (optional): error of a year's landscape snow days, melt-out and onset when the best-observed years are reconstructed from only k images (k = 0: the model alone), in days and relative to the year-to-year SD; `images_needed_scd`; the expected snow-day error of every image year from its number of images |
| `model_oof.csv.gz` | every observation's out-of-fold prediction (`p`) and climatology baseline (`p_base`), with `pix`, `date`, `fold`, `y`, `w` |
| `skill_melt_timing.csv` | model melt-out vs reconstruction per melt-timing class (MAE, bias, correlation of yearly anomalies) |
| `assim_tuning.csv` | the reconstruction's tuning grid (Brier score of withheld observations); the best value should not sit at an edge |
| `scenes_qc.csv` | every scene of snowman's scene table: `keep`, `reason` when left out (`no classification file`, `geolocation` (kinos' own check), `missing data` = 90 % or more of the landscape cloud or no data, `low confidence`, `snow pattern`), `n_obs` (observations it gave), the quality values (`na_cvr` share cloud/no data, `snow_cvr`, `avg_cert`, `cor_scd`, `cor_wat`), `n_splash` (snow labels dropped as wave splash on sea shores), registration shift and `r0` |
| `scenes_removed.csv` | scenes removed by the reconstruction's scene check |
| `sensor_effects.csv`, `sensor_scene_effects.csv` | (`sensor_effects()`) TM, ETM+ and OLI-2 differences against OLI |
| `sensor_trends.csv` | (`sensor_effects()`) for melt-out (`sdd`) and snow days (`scd`), days per decade over the image years: trend of the reconstruction (`recon_trend`), of the out-of-fold model (`model_trend`), of their difference (`difference`), and what the sensors' differences could add (`sensor_part`), each with its standard error (`_se`). A clear difference is a sensor effect or a change that the weather does not explain; compare it with `sensor_part` |
| `annual_model_folds.csv.gz` | (setting `fold_spread`) annual metrics of every fold model, an uncertainty estimate |

The landscape folder also has `geolocation.csv` (`check_geolocation()`). One row per scene:
- `ok`: used or not;
- `reason`, `evidence`: why, and which check decided. `evidence` = `snowman`: taken over from `snowman::locate_landsat()`,
  which has put displaced scenes in place before the classification. All its scenes are used, unshifted;
- `geo_dx`, `geo_dy`, `geo_terrain`: (snowman's check) the offset in pixels (east, south) that snowman has corrected, and
  whether it added a missing terrain correction;
- `shift_x`, `shift_y`: (kinos' own check, at sites made with older versions of snowman) the shift in pixels (east, south)
  with which the scene is read; 0 with snowman's check;
- `r0`: (kinos' own check) match with its place, and the test values.

---

## Working files

Not needed for interpreting results, but needed to rerun steps or for new analyses.
`clean_kinos()` removes them selectively.

| File | Holds | Read with |
|---|---|---|
| `daily/recon_<hyear>.rds`, `daily/model_<hyear>.rds` | daily snow probability, pixel (rows, as in `read_pixels()`) x day of the hydrological year (366 columns) | `read_daily_snow(ls, series, year)` |
| `weather/daily.csv.gz` | daily weather of the reanalysis cells: `T` (°C), `P` (mm), `SW` (W m⁻²), `Td` (dewpoint, °C), `VPD` (kPa), per `cell_id` and `date` | `read_weather(ls)` |
| `weather/cells.csv` | the reanalysis cells and their weights | |
| `pixels.rds` | the sampled pixels with their static context and weights | `read_pixels(ls)` |
| `obs.rds`, `scenes.rds` | Landsat observations at the pixels; the scenes and why some were left out | |
| `model/`, `curves/`, `features.rds` | the fitted models, model curves, weather features | |

Downscaled 30 m weather is not stored: `downscale_weather(ls, dates)` computes it.

---

## Which metric for which question

| Question | Use | Watch out for |
|---|---|---|
| How much snow, and how has it changed? | `scd` (pixels, maps), `snow_days` (landscape) | comparable everywhere, also where the snow is intermittent |
| When does the snow melt, and has it changed? | `sdd` trends | only where `trend_flag` / `trend_mask` is 0 (or 2); weak where `continuity_class` > 1 |
| When does the snow come? | `onset` trends | as for `sdd` |
| How fast does the landscape melt? | `melt90`, `melt50`, `melt10` | mid-winter thaws in intermittent landscapes |
| Long trends (from the 1950s) | `combined` series | before ~1984 they rest on the weather-driven model |
| Image-based trends only | `recon` series | from ~1984; TM years are sparser |
| Robust trend | `_sen` with `_mk_z` | compare with the least-squares trend |
| Does warmth or snowfall control melt? | `ctrl_*` layers, `climate_controls_*.csv` | image years; not in perennial snow |
| Does earlier melt expose vegetation to more heat? | `exposure_*`: the `_snow` part | downscaled weather: no inversions or cast shadows |
| Is the snow continuous at all? | `continuity_class`, `thaw_flag` | thresholds in `metrics$continuity` |
| Comparing landscapes | `summary/key_numbers.csv` via `collect_summaries()` | compare `timing_trend_share` and the continuity class before comparing melt-out trends |
