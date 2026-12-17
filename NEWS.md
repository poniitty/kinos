# kinos (development version)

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
