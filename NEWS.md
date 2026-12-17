# kinos (development version)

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
