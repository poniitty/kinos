# kinos (development version)

## Calm landscapes (0.0.0.9009)

* `wind_climate()` stopped with "missing value where TRUE/FALSE needed" where the wind of the weather data is never strong enough to
  move snow (found at Kilimanjaro). With fewer than 10 days of drift in the image years or in the years before, the drift direction and the change
  of direction and drift potential are NA now, the wind rose is empty, and the wind shelter of `snow_drivers()` is not weighted by direction.

## A run of all three packages as a test (0.0.0.9008)

ruska has a new test that runs snowman, kinos and ruska one after the other on a small synthetic area with known snow. It showed
that `run_kinos()` broke off where data are scarce:

* `map_snow()` stopped with "NAs are not allowed in subscripted assignments" when a metric had no values in some of the
  years but values in others, as the onset can have in the years with few images since the reliability rules
  (0.0.0.9002). The years with values are mapped now.
* **`run_kinos()` stopped at `climate_controls()` in landscapes with fewer than 15 image years**, so at every Sentinel-2 landscape, after
  the maps but before the summary. `climate_controls()` and `thermal_exposure()` are now left out with a message when there are too
  few years, or fewer than 30 pixels with enough of them. The regression across pixels copes with predictors that say
  the same.
* An analysis that fails for another reason does not hold up the others or the summary any more: `run_kinos()` names it in a
  warning, and the next `run_kinos()` repeats the analyses.
* `data-raw/make_test_dataset.R` keeps the "no data" value of the images. It had saved them with 65535 as "no data", which is the value of
  saturated pixels in Landsat images: in test data of TM and ETM+ up to two thirds of the snow lost its blue band. The
  classifications in the test data were not affected, nor was any real run.

## Follow-up of the review (0.0.0.9007)

* `snow_trends()`: the standard errors of melt-out trends with censored years (snow that survived the summer) allow for
  the autocorrelation of the years like those of the other pixels. They had been left as they were.
* The help of `assess_reliability()` gives the agreement of the model with the images by the anomalies. At Kilpisjarvi
  and Kosciuszko the new skill is at most 0.03 lower than the old one; at Kilimanjaro, where fewer years can be judged,
  it moves more, up and down. What is reported changes at none of them.
* **Do the growing numbers of images make a trend?** Hardly: with the years from 2013 thinned to the image numbers of
  1984-1998 the landscape's trends change by at most a fifth of their standard errors at Kilpisjarvi and Kosciuszko
  (README, "How many images a year needs"). The test is kept as `data-raw/image_number_trend.R`.

## Review of 2026-12-30 (0.0.0.9006)

* **The model's skill is judged on anomalies** (`assess_reliability()`). The correlation between the model and the
  reconstruction (and the images alone) was taken over plain yearly means of the pixel-years whose melt-out (onset) the
  images bracket. Those are other pixels every year: a year with late images is a year of late-melting pixels in the
  model, the reconstruction and the images alike. A simulated model without any skill between years reached r 0.94
  against the reconstruction and 0.85 against the images. Every value is now taken as its departure from the pixel's
  own normal (its mean out-of-fold model value over the image years) before the yearly means; the same simulation
  gives r 0. **Run `assess_reliability()` again at existing landscapes** (it needs no other step): `model_r` and
  `image_r` change, and with them possibly what is reported.
* **Trend standard errors: the autocorrelation of the years as in ruska.** `ols_trend()` used each series' own lag-1
  autocorrelation as estimated, which is too low in residuals around a fitted line and noisy for 40 years. It now
  undoes that bias (Kendall 1954), never goes below 0, and uses one value for all pixels of a landscape, series and
  metric. Simulated 95 % intervals (43 years, autocorrelation 0.35): 91 % held the truth before, 93 % now; without
  autocorrelation nothing changes. The Mann-Kendall z and the interval of the Theil-Sen slope are widened by the same
  factor (they had no allowance).
* `climate_controls()` also gives `r2_adj`, the explained variance adjusted for the four predictors. Unadjusted, four
  predictors explain about a tenth of the variance of 43 years and nearly a third of 15 years by chance, so `r2` of the
  image-only analysis (fewer years) and of the reconstruction were not comparable.
* `fit_snow_model()` says when the common number of boosting rounds was cut short because one fold stopped much
  earlier than the others.

## Repeated runs (0.0.0.9005)

* `fit_snow_model()` and `reconstruct_snow()` remove the stored daily series of an earlier run (`daily/`). Before,
  `model_daily()` found those of the earlier model and kept them, so that `landscape_snow()`, `thermal_exposure()` and
  the continuity of the model series described the earlier model when a landscape was fitted again.

## Geolocation: snowman's check is enough (0.0.0.9004)

* `snowman::locate_landsat()` 0.3.0 checks and corrects the geolocation of the scenes for all three packages.
  `check_geolocation()` now takes its result over from the scene table, without reading any image, and
  `prepare_observations()` does so by itself. Every scene of the table is used, unshifted: displaced scenes are in place
  already, and scenes whose place cannot be found have been set aside.
* kinos' own check remains for sites whose scene table does not have the new check, and with
  `check_geolocation(source = "images")`.
* `run_kinos()` reads the observations again, and redoes what depends on them, when snowman has corrected scenes since:
  a shift that kinos had found itself would otherwise be applied to a scene that is in place by now.
* `clean_kinos("imagery")` no longer asks for kinos' own check where snowman's is there.

## Review of the methods and the code (0.0.0.9003)

* **Sensors and trends.** `run_kinos()` now runs `sensor_effects()` after the trends. Besides the
  differences between the sensors' snow labels it reports what they can do to the trends
  (`results/diagnostics/sensor_trends.csv`): the level differences in days of melt-out and snow cover,
  times the change of each sensor's share of the observations, with standard errors, beside the trends
  of the reconstruction, of the out-of-fold model and of their difference over the same years. At
  Kilpisjarvi, Kosciuszko and Kilimanjaro the sensors could add -0.2 (SE 0.4), +0.1 (0.2) and -0.1 (1.4)
  days per decade to melt-out trends of -2.2, -5.2 and +1.9. With `sensor_correction = TRUE`,
  `run_kinos()` now makes the first model and the comparison by itself. Landscapes with smooth snow
  patterns get a level difference too (before: nothing), and too few scenes no longer stop the function.
* **The model against the images alone.** The reliability table has `image_r` and `image_mae`: the
  out-of-fold model against the middle of the melt (onset) bracket, in which the model has no part.
  Melt-out holds: r 0.97 at Kilpisjarvi and 0.86 at Kosciuszko (against the reconstruction 0.98 and
  0.90). Onset does not: 0.20 and 0.55 (against 0.63 and 0.95), partly because an image can catch an early
  snowfall that did not last. Take onset and its hindcast as the least certain result.
  `climate_controls(series = "images")` does the same for the climate controls and is part of
  `run_kinos()` (Kilpisjarvi: R2 0.68 against 0.71, the coefficients of melt warmth equal).
* **Scene check after the fit.** The robust z of a year's deviation used a scale 1.48 times too large
  (`1.4826 * mad()`, where `mad()` holds the factor already), so "z > 3" was z > 4.4. Now as documented:
  more years are examined (at Kilpisjarvi and Kosciuszko one year each instead of none; no scene was removed).
* **Accumulated precipitation.** ERA5-Land's gridded files give precipitation accumulated from 00 UTC. In
  dry climates with short showers the test for this could fail, and the accumulations would have been summed
  as hourly amounts (made-up example: 5100 instead of 410 mm a year). The convention is now read from the
  radiation, which leaves no doubt.
* **Bands of the driver models.** The 95 % bands and p values of `snow_drivers()` come from spatial blocks
  (block jackknife). Bands for independent pixels held the true effect in 17-37 % of simulated cases with
  spatially correlated residuals, the new ones in 83-91 %.
* **Diffuse light.** `downscale_weather()` and `thermal_exposure()` use the relation of Erbs et al. (1982)
  for long days where the day is long (before: the one for short days all year; diffuse share 0.04-0.08
  too small in summer).
* **Cores.** `threads` is by default the number of CPUs of the job (at most 8), not of the computing node,
  and all worker processes start with one thread each and may use all CPUs of the job (on clusters that
  bind OpenMP threads they could all end up on one core).
* The tuning of the reconstruction warns only when the edge of the grid beats every setting inside it by
  more than 1 %.
* Key numbers: standard errors of the landscape trends (`*_trend_se`), sensor and image-only checks.
* The package description no longer promises projections, which are not part of the package.

## Reliability rules: leave out what the images or the model cannot carry (0.0.0.9002)

* New `assess_reliability()`, run by `reconstruct_snow()` (and by `run_kinos()` for landscapes
  reconstructed earlier, which then redoes trends, maps and summary). Per metric (melt-out, onset, snow
  days) the out-of-fold daily model is compared with the reconstruction where the images pin the metric
  down (melt and onset bracketed by images within 20 days; snow days in the better-observed half of the
  years). Model reliable when the yearly anomalies correlate >= 0.7 (`reliability$min_model_r`).
  Where it is, everything is kept, the reconstruction in every image year however few images it has.
  Where it is not, the hindcast, its trends and the model runs are left out, and the reconstruction only
  where the images carry it. Onset and melt-out are left out where more than half of the landscape is
  ephemeral. Tested: Kilpisjarvi, Andoya, Adventdalen keep all values (r 0.91-0.99); Kilimanjaro keeps
  snow days and snow cover from 2008 on (r 0.66 for snow days, 0.06 for melt-out; 77 % ephemeral).
* `read_annual(reliable = TRUE)` applies the decisions, and so do the trends, maps, landscape snow
  tables, continuity and thermal exposure; `snow_sensitivity()` and `attribute_trends()` return nothing
  where the model is not reliable. Key numbers: section `reliability`.
* New `image_sensitivity()`: the image-thinning test as a quick diagnostic (5 years, 400 pixels, 3
  draws, parallel; about a minute per site instead of 10-35 for the full test it replicates). Error of a
  year's landscape snow days, melt-out and onset against the number of images, a non-increasing fit,
  the images a year needs, and the expected error of every image year.
* Trends now run over the years that have values, and the survival trend is left out with melt-out.

## Snow loss without warm air, rarely snowy cells, and traceable runs (0.0.0.9001)

* The pixel snowpacks of the daily model (and the two simple snowpack features) can now lose snow below
  0 °C, by sunshine and dry air: ablation index = positive degree days + exp(T / 4) x (a x SW/100 +
  b x VPD). a and b are chosen per landscape by `prepare_weather()` (grids
  `weather$ablation_sw_grid`, `ablation_vpd_grid`, on `ablation_pixels` sampled pixels); a = b = 0
  (degree days alone, as before) unless another pair improves the calibrated snowpacks by more than
  `ablation_min_gain`. At high tropical summits, where the air is below 0 °C on nearly every day, the
  old snowpacks never emptied: on Kilimanjaro (10 km around Kibo) the Brier score of the calibrated
  snowpacks fell from 0.55 to 0.16 and the out-of-fold skill of the model rose from 0.085 to 0.092
  (from 0.04 to 0.09 at 4800-5100 m). Elsewhere: Kilpisjarvi and Andoya keep degree days alone (skill
  0.551 -> 0.554 and 0.548 -> 0.554 with the new features), Adventdalen takes some sunshine loss
  (0.390 -> 0.417).
* New weather features: memories of shortwave radiation (`sw_m5`, `sw_m20`), of the ablation index
  (`abl_m5`, `abl_m20`, when it differs from the degree days) and of the vapour pressure deficit
  (`vpd_m5`, `vpd_m20`); `humidity = "auto"` (new default) uses the dewpoint features when the weather
  has the dewpoint.
* The pixel accumulation multipliers now reach 0.02 (`bucket_m_grid`, before 0.2), for weather with far
  too much precipitation (ERA5-Land gives about 3700 mm a year around Kibo).
* `pixels$rare_snow_min_days` (1): cells where snowman has no snow-cover duration (snow too rare for its
  fit) are kept with its raw duration (`scd_raw`) where snow was seen on at least that many days a
  year. On Kilimanjaro this adds the zone between about 4000 and 4800 m.
* `fit_snow_model(curves = FALSE)` fits and writes the skill only, to compare settings quickly;
  `results/diagnostics/model_oof.csv.gz` keeps every observation's out-of-fold prediction.
* `run_kinos()` reads the observations again (and runs all later steps) when `scenes.rds` holds scenes
  that failed with an error, when the geolocation check is newer than the observations, or after it
  reruns the geolocation check.
* Every step in `kinos.rds` records the kinos version and git commit that made it (`kinos_build()`),
  and `run_kinos()` prints them: an R session that still runs an older kinos after an install shows.
* Landscapes made before this version keep their stored settings, so these changes apply to them only
  after their weather settings are updated: new `update_settings()` (see README, "Updating the settings
  of a landscape").

## Snow-season wind, terrain predictors and GAM driver analysis (replaces change_controls())

* `get_weather()` also downloads the ERA5-Land 10 m wind. For a landscape that already has weather,
  `get_weather(ls)` downloads only the wind (`weather$wind = FALSE` turns this off).
* New `wind_climate()`: wind and drift potential of the snow-accumulation days (below 0 °C) per year,
  the drift rose, and whether the wind of the years before the images differs from the image years
  (direction turn, speed, drift potential, with bootstrap intervals; trends). If it changed, the
  model hindcast of those years rests on a weaker footing (`results/wind/wind_summary.csv`).
* New `terrain_predictors()`: wind shelter (Winstral Sx within 300 m, weighted by the drift rose),
  sky-view factor (1 km) and distance to the sea for the sampled pixels.
* New `snow_drivers()`, harmonized with ruska's `greening_drivers()`: GAMs of typical snow, trends,
  Sen slopes and year-to-year variability of melt-out, onset and snow cover duration across the
  sampled pixels on terrain predictors, with predictor screening, precision weights, spatial-block
  cross-validation, importance, response shapes and figures (`results/drivers/`). Needs mgcv.
* `change_controls()` is removed; `run_kinos()` runs `wind_climate()` and `snow_drivers()` for
  "typical", "trend" and "variability" in the analyses, and `kinos_summary()` reports them.

## Fix: scenes lost in prepare_observations() on several workers

* With more than one worker (`threads` > 1), every scene in which a shore pixel looked snowy failed
  with "could not find function shore_splash" and was left out silently: the shoreline-splash rule
  called kinos functions that the worker processes, which do not load kinos, could not see. At
  Kilpisjarvi (20 x 20 km) this dropped 568 of 1313 scenes, mostly March to June, so the snow season
  lost most of its observations. Fixed (`run_parallel()` now sends the helper functions to the
  workers), and a scene that fails with an error now gives a warning instead of disappearing.
* The shoreline-splash test is now applied only at the sea: water bodies whose level is at most
  `observations$shore_max_water_elev` (10 m; the low 5 % of their DEM elevation, or of the land next to
  them). Splash is a problem of rough sea shores (clear at sub-Antarctic islands), not of lakes.
  Rerun from `prepare_observations()` on: `run_kinos(ls, redo = c("observations", "model",
  "reconstruction", "trends", "maps", "model_daily", "summary"))`.

## Which scenes are used, and why not

* `prepare_observations()` keeps every scene of snowman's scene table in `scenes.rds`, also those
  without a classification file (before, they were dropped silently), and writes
  `results/diagnostics/scenes_qc.csv`: one row per scene with `keep`, the `reason` it was left out,
  the number of observations it gave and its quality values. The log line now counts the reasons.

## Fix: pixels without a lasting snow season in any year

* `snow_trends()` failed with "missing value where TRUE/FALSE needed" when a pixel had no lasting
  snow season in any year of a series (coastal lowland pixels in the image years) while all other
  pixels were seasonal: its survival share was NaN and its persistence class NA. A year without a
  lasting season now counts as a year the snow did not survive, so such a pixel is seasonal with an
  absent share of 1 (trend flag 1: melt-out and onset trends left out, snow-day trend kept). The
  survival share (also in `map_trends()` / `map_summary()`) is now taken over all years with data, not
  only the years with a melt-out.

## Output documentation

* `OUTPUTS.md`: every output file a user needs, its variables, units and conventions, and a
  guide to which metric answers which question; linked from the README and from each landscape's
  `summary/README.md`.
* `summary/pixels.csv.gz`: one `design_w` column (was `design_w.x` and `design_w.y`), `slope` in
  degrees (was radians). `continuity_pixels_recon.csv`: the normalised weight is now `weight` (was
  mislabelled `design_w`). Units of the thermal-exposure and climate-control trends in the key
  numbers now say per decade.

## Snow continuity, Theil-Sen trends, years without snow, climatic treelines

* `snow_continuity()`: how continuous the snow cover is in the snow season, per pixel and for the
  landscape: snow-covered share of the season, thaws (snow-free spells of >= 3 days) per season, share
  of snow days outside the season, years without a lasting season; classes continuous / intermittent /
  ephemeral; landscape trend of the continuity; map `results/maps/continuity_recon.tif` (layers also
  in `map_summary()`), key numbers in the summary. Run by `run_kinos()`. Kilpisjarvi continuous (0.96
  of the season snow-covered, 0.2 thaws), Andoya intermittent (0.86, 1.4 thaws), Adventdalen
  continuous (0.93). Where the snow is not continuous, snow days are the robust measure, not
  melt-out and onset dates.
* Theil-Sen slopes (median of the pairwise slopes between years) with their 95 % interval and the
  Mann-Kendall z beside every least-squares trend: `snow_trends()` (`_sen`, `_sen_lo`, `_sen_hi`,
  `_mk_z`), the landscape trends of `landscape_snow()`, `map_trends()` and `map_summary()`
  (`<metric>_sen_<first>_<last>`; `sen = FALSE` leaves them out), and the key numbers.
* Years without a lasting snow season: melt-out and onset trends are left out where a snow season did
  not form in every year (setting `trends$max_absent`, default 0), in the pixel trends, the trend maps
  and the summary map; means, changes and variability stay; snow-day trends stay (a snowless year is
  no snow days, not missing). New: `absent_<series>_share` and `trend_flag_<series>` (0 comparable, 1
  no snow in some years, 2 occasional summer survival, 3 frequent or perennial snow) in
  `pixel_trends.csv`; `absent_share` and `trend_mask` (same codes) in the trend and summary maps; key
  numbers `timing_trend_share` and `no_snow_some_years_share`.
* Continuity flags per cell and pixel: `thaw_flag` (1 where the season has on average 1 or more thaws)
  and `continuity_class` in the summary map; `cont_class`, `cont_thaw_flag` in `summary/pixels.csv.gz`.
* `find_treeline()` accepts only a climatically controlled treeline: besides a sharp transition
  (`max_width_m` now 250 m), forest must lie near the line along most of its length (forest nearby in
  at least 80 % of the belt below the line) and reach up to it, and elevation and aspect must explain
  the forest pattern. Patchy forest (plantations, remnants) gives "no climatically controlled treeline
  in the area": nothing masked, no tundra polygons, no treeline numbers in the summary (new key number
  `treeline_status`: 1 climatic treeline, 2 forest but no climatic treeline, 3 no forest).

## Fix: thermal exposure summary

* `thermal_exposure()` listed `gdd_free_interaction` twice in its summary (and in the key numbers, as
  `gdd_free_interaction.1`) and left out `sw_free_interaction`; both interaction parts are now there once.

## check_geolocation() keeps a finished check

* `check_geolocation()` now skips the check when the landscape already has one (`geolocation.csv`) and
  says so; `redo = TRUE` checks again. A rerun of a workflow script no longer reads every image again.

## Fix: areas west of Greenwich

* `get_weather()` failed with "[crop] extents do not overlap" for areas at negative longitudes (e.g.
  Scotland) when the cached ERA5 grid was in 0-360 longitudes. The grid is now always turned to
  -180-180 when read, and an area that really is outside the grid gets an error that gives both extents.

## One-file map summary

* `map_summary()`: `results/maps/snow_summary.tif`, one multi-layer GeoTIFF from the annual maps:
  snow days, melt-out and onset per decade, over the 1991-2020 normal (and the change of the last full
  decade against it) and over years of your choice; persistence class and survival share; trends of
  1951, 1984 and 2000 to the present and of a period of your own; year-to-year variability (detrended
  SD, 2000 onwards); and per cell the climate controls of melt-out (explained variance, winter vs
  spring and temperature vs snowfall shares, a temperature-vs-snowfall index). Layers described in
  `snow_summary_layers.csv`. `run_kinos(ls, summary_map = TRUE)` writes it after the maps.
* `map_trends()` keeps writing one period per file.

## Dewpoint, output layout, daily snow-covered area, treeline

* Weather: the 2 m dewpoint is downloaded with the other ERA5(-Land) variables (`weather = list(dewpoint
  = TRUE)`, default). Caches from before are downloaded again once. The daily weather holds `Td` (daily
  mean) and `VPD` (kPa, daily mean of the hourly deficits; the deficit of daily means would be too small).
  `sat_vp()` and `vpd()` compute them. A raster archive can give `Td` in `era_var_map()`.
* Optional humidity in the daily model: `weather = list(humidity = TRUE)` adds the band dewpoint,
  memories of positive dewpoint degree days (condensation on the snow) and the VPD; `phase =
  "wetbulb"` splits rain and snow at an approximate wet-bulb temperature. Off by default until tested.
* Outputs: all results in `results/` (annual tables, trends, maps, analyses, drivers, treeline;
  diagnostics such as model skill in `results/diagnostics/`), the key summary in `summary/`. Results in
  the old places are still read. `clean_kinos(ls, "work")` removes all working files (features, curves,
  models, daily probabilities, observations, per-fold model spread); `clean_kinos(ls, "final")` also
  removes the weather and the geolocation table and keeps only `summary/`, `results/`, `pixels.rds` and
  `kinos.rds` (refused until the summary is written and the results are in `results/`).
* `landscape_snow()` writes `results/landscape_sca_daily.csv.gz`: the daily snow-covered area of the
  whole period (reconstruction, the model before it shifted by the mean difference by day of the
  year) in share and km2 of the analysed area, with SE (sampling of the stratified pixel design; before
  the images also the model error).
* `find_treeline()`: the elevational treeline from WorldCover forest and elevation (aspect of the
  hillside, gentle planar trend), drawn conservatively; used only where the forest-tundra transition
  is clear; `results/tundra.gpkg` holds the tundra polygons.
* Masks: `forest_mask = "forest"` (default; WorldCover forest left out), `"treeline"` (land below the
  treeline left out, forest above it kept; back to `"forest"` where no treeline is found) or `"none"`
  (warning: not reliable under a canopy); `water_mask = TRUE` (default; `FALSE` warns that ice
  dynamics are outside what kinos was built and validated for). They apply to the sampling and so to
  the maps, the snow-covered area and all analyses; `esalc_exclude` now holds the further classes
  (cropland, built-up).

## Analyses and packaged outputs

* Daily snow probabilities are stored: `reconstruct_snow()` writes the image-anchored ones
  (`daily/recon_<year>.rds`), the new `model_daily()` those of the full model for every hindcast year
  (`daily/model_<year>.rds`); percent, compressed (about 8 MB per landscape of 1000 pixels for 43 + 76
  years). Read them with `read_daily_snow()`; `clean_kinos(ls, "daily")` removes them.
* `landscape_snow()`: the share of the whole landscape that is snow-covered, day by day (design-weighted
  over the pixels), and per year the landscape's snow days, the days its cover falls below 90, 50 and 10 %,
  the day it reaches 50 % in autumn, the end-of-summer snow and monthly cover, with trends (model, recon
  and combined series).
* `climate_controls()`: per pixel, melt-out regressed on accumulation snowfall and temperature and on
  melt-period warmth and radiation (windows set by the pixel's mean melt-out); Shapley shares of the
  explained variance (winter against spring, temperature against precipitation and radiation); the
  melt-out trend explained by each variable's trend; across pixels the relation of all this to elevation,
  mean snow-cover duration and terrain (cluster-robust weighted least squares) and quintile summaries.
* `downscale_weather()`: daily temperature (lapse rate) and shortwave radiation (diffuse and direct beam,
  the beam on the slope by its clear-sky geometry) at 30 m for given dates or summed over a period, on
  demand.
* `thermal_exposure()`: degree days and radiation of the snow-free period per pixel and year with the
  downscaled weather; their trend split into a climate part (mean snow calendar), a snow part (mean
  weather: the exposure gained or lost by earlier or later snow) and the interaction.
* `change_controls()`: per pixel the trend and the year-to-year variability of melt-out, onset and snow
  days, and their relation to terrain and the whole-period mean (not the first years, which would bring
  regression to the mean; a check is written).
* `kinos_summary()`: `summary/key_numbers.csv` (the same rows for every landscape), `summary/pixels.csv.gz`
  (one row per pixel with all results), `summary/landscape_annual.csv` and a `README.md` describing every
  output. `collect_summaries()` stacks the key numbers of many landscapes (long and wide).
* `run_kinos()` runs the analyses and the summary at the end (`analyses = TRUE`).

## Number of sampled pixels as an argument

* `sample_pixels(ls, n = ...)`: the number of random pixels (the late-melting tail included; study
  points come on top). NULL (default) keeps the setting `n_random` (1000). Capped at the new setting
  `max_random` (10000), which can be raised with `kinos_settings(max_random = ...)`. The value used is
  stored in the landscape's settings.
* The late-melting tail is at most a tenth of the sample (unchanged for the default 1000 pixels: 100).
* A message says when the thinned lattice has fewer valid cells than asked for.

* Experimental sensor correction (`sensor_effects()`, setting `model$sensor_correction`). TM and ETM+
  see the landscape more blurred than OLI: on a late-lying patch they see less snow, around it more.
  `sensor_effects()` compares each sensor with OLI (TM through ETM+) in the years both imaged the
  landscape, scene by scene against the out-of-fold daily model: a level shift and an edge effect
  proportional to the pixel's local excess of snowman snow-cover duration over its neighbours. Scenes
  are the unit (robust regression with year effects), standard errors are calibrated by placebo
  splits of the OLI scenes, and effects are shrunk to zero unless clearly present. With the correction
  on, the daily model and the reconstruction describe the snow as OLI would see it, and TM/ETM+
  observations are compared with it through their sensor's offset. On the test landscapes the edge
  effect of ETM+ was -0.26 (Kilpisjarvi) and -0.39 (Andoya) logit per 10 days of local excess; TM did
  not differ from ETM+; level shifts were not significant except a small one at Andoya. With the
  correction, the remaining ETM+/OLI edge difference fell from -0.34 to -0.10 (Kilpisjarvi) and from
  -0.48 to -0.05 (Andoya), out-of-fold skill improved slightly, and 1984-2026 trends changed by
  0.0-0.2 days per decade (most for late-lying patches). Off by default while it is tested further.

* `map_snow()`, `validate_maps()` and `map_trends()` use the distance to the sea or a large lake as a
  predictor, log10(m + 30), capped at `sea_max_km` (50). Sea = connected water of the snowman land
  cover of at least `sea_min_km2` (10), or reaching the raster edge; a sea outside the raster can be
  given as `sea_polygons` (file or sf, e.g. a coastline). On the 8 km test windows the map accuracy for
  left-out pixel clusters barely changed (within an 8 km window elevation and position already carry
  it); the predictor is there for larger landscapes where coast and inland differ at the same
  elevation.

* Shoreline splash: `prepare_observations()` drops a snow label at a cell within `shore_px` (2) pixels
  of the sea or a large lake (`shore_min_km2` = 1, or water reaching the raster edge) when the land
  behind the shore is clear and nearly snow-free (< `shore_max_context_snow` = 10 % snow within
  `shore_context_px` = 6 pixels) and the adjacent water is open. Snow on the shore with snow on the land
  behind it, or on ice-covered water, is kept. Setting `shore_filter` (default `TRUE`); `scenes.rds`
  counts the dropped labels per scene in `n_splash`. With the default one-pixel buffer around water few
  sampled pixels are on the shore; the rule is there for runs that sample shore and water cells (ice).
* `fit_snow_model()` keeps only the trees of its fold and full models (the trained boosters held their
  training data): peak memory on the Andoya test (1000 pixels, 775k observations) fell from more than
  6.4 GB, which ran out on an 8 GB machine, to 2.7 GB. Predictions are unchanged.

* Geolocation: a second, independent test against the terrain shading of the DEM at each scene's sun
  position (FFT masked cross-correlation, shifts up to `max_far_km` = 2.1 km). TM scenes displaced by
  up to about 2 km are now registered when the fingerprints confirm the offset (or the terrain peak is
  very strong); scenes confirmed in place by the terrain are kept even when the fingerprints are flat.
  Shifted Tier 1 scenes are no longer used as references. New columns: `evidence`, `sun_elev`,
  `terrain_r0`, `terrain_r`, `terrain_dx`, `terrain_dy`, `terrain_z`.
* The observation quality control of `prepare_observations()` is done on the moved scene, so that a
  displaced scene is compared with the snow variables of its true place.
* The DEM is read from `predictors/COPDEM.tif` (snowman now downloads the Copernicus GLO-30 DEM), or
  from `ALOSDEM.tif` of earlier snowman versions.
* Wider default tuning grid of the reconstruction: pixel SD 0.8-12.8 and time-scale multiplier
  0.125-2 (5 x 5 settings; Kilpisjarvi ended at the edge of the 4 x 4 grid). The edge warning now comes only when the edge setting is more than 1 % better than its neighbour inside the grid; otherwise a message says the score has levelled off.
* Skill against a baseline: `model/cv.csv` now gives the Brier score of the out-of-fold model, that
  of each pixel's normal season (its monthly climatology from the training years) and the skill score
  1 - B / B0; `model/skill.csv` by season (onset, melt) and by melt timing of the pixels (terciles of
  the snowman snow-cover duration). `reconstruct_snow()` writes `model/skill_melt_timing.csv`: model
  melt-out error against the reconstruction per melt-timing class, and how the classes co-vary.
* Persistent snow: persistence classes (seasonal, occasional, frequent, perennial; thresholds in
  `trends$persistence`) in `snow_trends()`, which gives only the trends each class supports and a
  logistic survival trend for all non-seasonal pixels. New `map_trends()`: trend maps from the annual
  maps, masked by the same classes.
* Optional uncertainty of the reconstruction (`assim$n_samples`): standard deviations of the annual
  metrics from draws of the corrections.
* Driver analyses on a new internal engine that reruns the fitted daily model with any daily weather
  (the basis of later projections): `snow_sensitivity()` (response to +1 C spring-summer warmth and
  +10 % accumulation-season precipitation, control index), `attribute_trends()` (runs with the
  temperature and the precipitation trend removed), and `annual_drivers()` (per-pixel censored
  regression of melt-out on winter snowfall and spring warmth, pooled by empirical Bayes).
* `check_geolocation()` rewritten to keep every scene that is not clearly wrong, whatever its tier:
  each scene is correlated with its same-season Tier 1 reference over shifts of up to
  `max_search_px` (12) pixels. Scenes in place pass (shifts up to `max_shift` = 3 px are registered);
  scenes whose best match is a good, distinct match farther away are "displaced" and registered (many
  Tier 2 TM scenes are 5-11 px off); only scenes with no clear match and a poor match with their own
  place (`r0 < min_r0`) fail. Untested scenes are kept for both tiers. The fingerprints are read only
  at the sampled lattice for the references and per scene for the shift search, so memory no longer
  grows with the number of shifts. A scene fails only with a large clear area (`min_clear`): in mostly
  cloudy scenes the few clear pixels say little. Adventdalen (Svalbard, half Tier 2): 16 of 1076
  scenes fail (304 with the old peak test), all of them visibly another place or garbled;
  Kilpisjarvi: 64 of 1176 (153 before), and 25 scenes registered (12 displaced by 5-11 px).
* The snowpix steps as functions: `sample_pixels()`, `prepare_observations()`, `prepare_weather()`,
  `fit_snow_model()`, `reconstruct_snow()`, `snow_trends()`, `map_snow()`, `read_annual()`, and
  `run_kinos()` for all of them (finished steps are skipped).
* `prepare_observations()` leaves out scenes that fail `check_geolocation()` and reads shifted scenes
  from their shifted pixels; optional down-weighting of weakly matching scenes (`geo_weight`).
* Leak-free cross-fitting in `fit_snow_model()`: pixel snowpack parameters and the pixel climatology
  are learned from the training years of each fold only (the snowpack errors are accumulated per year
  in one pass, so this costs no extra pass); the number of boosting rounds is the minimum of the mean
  validation curve of the folds. Out-of-fold skill in `model/cv.csv`. Optional `fold_spread`.
* The hindcast starts at the first hydrological year with `spinup_days` of weather before it (1951 for
  ERA5-Land), found automatically.
* `censored_trend()` no longer drops pixels whose Tobit fit gives a warning; only errors, no
  convergence or non-finite estimates count as failures.
* `read_annual(series = "combined")`: the reconstruction extended back with the model series shifted
  per pixel by its mean difference to the reconstruction, so there is no step where the images begin.
* `map_snow()`: per-year models as in snowpix (default), or low-rank annual maps (mean map +
  `n_components` patterns of year-to-year variation, `method = "lowrank"`). `validate_maps()` compares them by leaving out pixel
  clusters.
* `reconstruct_snow()`: wider tuning grid (pixel SD 0.8-6.4, time-scale multiplier 0.25-2), tuned
  on a random subset of `tune_n_years` years, with a warning when the best setting is at the edge of
  the grid. The years run on fresh R processes instead of forks: forked copies of a session that has
  just fitted the model ran out of memory.
* `clean_kinos()` removes intermediate files, models, observation tables, snowman imagery or
  predictors on request; nothing is deleted automatically, and the imagery only after the
  geolocation check.
* Scene geolocation check: `check_geolocation()` tests every Landsat scene against its own landscape
  with image fingerprints (NDVI and NIR of clear snow-free pixels, NDSI of clear pixels): the
  correlation with a same-season reference from other years must peak at zero shift (ruska-style
  peak test, weighted by the reference's odd/even-year reliability). Tier 2 scenes must pass a
  stricter peak; snow-covered scenes cannot be tested and pass. Consistent one-pixel offsets are
  recorded as a shift. Results go to `geolocation.csv` (`read_geolocation()`). Needs the raw
  imagery, so run it before deleting images. Classification-based fingerprints were dropped: the
  classifiers' static predictors make misplaced scenes look right.
* Package skeleton: `kinos_settings()` (all settings of the snowpix workflow, grouped by step),
  `kinos_landscape()` / `load_landscape()` (a landscape linking snowman outputs to a kinos folder,
  by default the subfolder `kinos/` of the snowman site folder).
* Weather module: `get_weather()` downloads ERA5-Land (default) or ERA5 hourly time series from the
  Copernicus Climate Data Store for the reanalysis cells of a landscape, sums them to daily values in
  local solar time (T, P, downward solar radiation SW), and caches them per cell (`kinos_cache()`);
  only missing days are downloaded, many landscapes are requested together, and interrupted runs
  resume. `source = "rasters"` reads an existing daily GeoTIFF archive (`era_var_map()`).
  `era_grid()` gives the land mask and orography of the reanalysis grids; `cds_check_key()` explains
  the CDS set-up.
