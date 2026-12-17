# kinos
Pekka Niittynen

An R package for fine-scale snow monitoring, hindcasting and forecasting.

The plan is to use earlier snowman R package (poniitty/snowman) as an engine in downloading and classifying the Landsat imagery from 1984. The kinos will combine the sparse Landsat information to ERA5-land weather reanalyses and reconstruct the full snow dynamics from 1984 to present. The same models can be used to hindcast and forecast the snow dynamic estimates to the past and to the future.

kinos (Finnish for *snowdrift*) reconstructs the daily snow cover of a sample of 30 m pixels in a
landscape from the Landsat or Sentinel-2 snow classifications of the
[snowman](https://github.com/poniitty/snowman) package and daily weather from the ERA5-Land or ERA5
reanalyses. It hindcasts the snow cover back to the start of the reanalysis, can project it with
other weather, and gives annual melt-out, snow onset and snow-day sums per pixel and year, their
trends and annual maps.

**Status: in development.** The weather module works; the snow model steps are being ported from
the snowpix workflow (see [DESIGN.md](DESIGN.md)).

## Installation

```r
# install.packages("pak")
pak::pak("poniitty/kinos")
```

## Weather data: one-time set-up

kinos downloads ERA5-Land (default, 0.1 degree, from 1950) or ERA5 (0.25 degree, from 1940) hourly
time series from the Copernicus Climate Data Store (CDS) and turns them into daily weather.

1. Create a free account at <https://cds.climate.copernicus.eu>.
2. Copy the personal access token from your profile page and make it available to R, e.g. in
   `~/.Renviron`: `CDSAPI_KEY=<token>` (or `key: <token>` in `~/.cdsapirc`).
3. Accept the licences once on the dataset pages:
   [ERA5-Land time series](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries) and
   [ERA5 time series](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels-timeseries).

Downloads are cached per weather cell (`kinos_cache()`, or `options(kinos.cache = "/path")`), so
neighbouring landscapes share them and nothing is downloaded twice.

## Use so far

```r
library(kinos)

# a landscape: the snowman outputs of one site and a kinos output folder
ls <- kinos_landscape("kilpisjarvi", snowman_dir = "/scratch/snow/landsat",
                      out_dir = "/scratch/snow/kinos")

# daily weather of the landscape's ERA5-Land cells (T degC, P mm/day, SW W/m2)
ls <- get_weather(ls)
w <- read_weather(ls)

# or for any area, without a landscape
w <- get_weather(sf::st_read("my_area.gpkg"), source = "era5", years = c(1940, 2025))

# or from an existing archive of daily GeoTIFFs
ls <- get_weather(ls, source = "rasters", dir = "/data/ERA5_daily",
                  vars = era_var_map(T = list(pattern = "2m_temperature", scale = 0.1, offset = -273.15),
                                     P = list(pattern = "total_precipitation", scale = 0.01),
                                     SW = list(pattern = "surface_solar_radiation_downwards", scale = 1 / 86400)))
```

Related packages: [snowman](https://github.com/poniitty/snowman) (snow classification and multi-year
snow variables from satellite images) and ruska (vegetation phenology).
