# Makes the reanalysis grids shipped with kinos (inst/extdata/era5land_grid.tif and era5_grid.tif):
# land (ERA5-Land: 1 where the cell has data; ERA5: land fraction) and elevation (m) of every cell.
# Needs a CDS key (see ?kinos::cds_check_key) and the accepted licences of "ERA5-Land hourly data from
# 1950 to present" and "ERA5 hourly data on single levels from 1940 to present". Run from the package
# root:  Rscript data-raw/era_grids.R
devtools::load_all(".")
for (s in c("era5land", "era5")) {
  dest <- file.path("inst", "extdata", paste0(s, "_grid.tif"))
  if (file.exists(dest)) { message(dest, " exists"); next }
  make_era_grid(s, dest)
  r <- terra::rast(dest)
  message(dest, ": ", paste(dim(r), collapse = " x "), ", ", round(file.size(dest) / 1e6, 1), " MB")
  print(terra::global(r, c("min", "max"), na.rm = TRUE))
}
