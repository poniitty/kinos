# kinos (development version)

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
