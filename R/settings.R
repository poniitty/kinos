#' Settings of a kinos run
#'
#' Returns the settings of all steps, grouped by step, with the defaults of the snowpix workflow.
#' Change any of them by name: either a whole group as a list (only the elements given are
#' changed), or a single setting by its own name when that name occurs in one group only.
#'
#' Groups:
#' * `pixels`: the pixel sample (number of random pixels, strata, snowbed tail, clusters), the masks
#'   (`forest_mask = "forest"`, `"treeline"` or `"none"`; `water_mask`), excluded land cover, glaciers.
#' * `observations`: scene quality control and observation weights.
#' * `weather`: weather source and period, selection of reanalysis cells, elevation bands, rain-snow
#'   split, weather memories, degree-day snowpacks, dewpoint and humidity (`dewpoint`, `humidity`, `phase`).
#' * `season`: season regime and start of the hydrological year (`"auto"`: detected per landscape).
#' * `model`: the daily LightGBM model.
#' * `assim`: anchoring of the model curves to the observations.
#' * `scene_qc`: removal of single uncorroborated scenes that drive a drastic anomaly year.
#' * `metrics`, `trends`, `maps`: annual metrics, trend periods, annual maps.
#' * `threads` (default: the CPUs of the session or computing job, at most 8), `seed`.
#'
#' @param ... Settings to change, e.g. `n_random = 2000`, `weather = list(source = "era5")` or
#'   `assim = list(sd = c(landscape = 1.5, cluster = 1, pixel = 0.8))`.
#' @return A list of class `kinos_settings`.
#' @examples
#' s <- kinos_settings(n_random = 2000, source = "era5")
#' s$pixels$n_random
#' s$weather$source
#' @export
kinos_settings <- function(...) {
  s <- kinos_defaults()
  args <- list(...)
  if (length(args)) {
    if (is.null(names(args)) || any(!nzchar(names(args)))) stop("Give every setting by name")
    for (nm in names(args)) s <- set_setting(s, nm, args[[nm]])
  }
  class(s) <- c("kinos_settings", "list")
  s
}

#' Bring settings of an existing landscape to the current defaults
#'
#' A landscape keeps the settings it was made with, so new defaults of a newer kinos (new settings, or
#' changed values) do not reach it by themselves. This replaces the settings of the groups given by the
#' current defaults, keeping the settings named in `keep` (and any other group as it is), and saves
#' the landscape. Rerun the steps that use the group afterwards.
#'
#' @param ls A landscape.
#' @param groups Setting groups to renew (e.g. `"weather"`, `"pixels"`, `"model"`).
#' @param keep Settings to keep as they are, by name (in any of the groups), e.g. the weather source.
#' @return The landscape, invisibly, with the changes printed.
#' @examples
#' \dontrun{
#' ls <- update_settings(ls, "weather", keep = c("source", "dir", "vars"))
#' run_kinos(ls, redo = c("features", "model", "reconstruction", "trends", "maps", "model_daily", "summary"))
#' }
#' @export
update_settings <- function(ls, groups = "weather", keep = c("source", "dir", "vars")) {
  check_landscape(ls)
  def <- kinos_defaults()
  for (g in groups) {
    if (!g %in% names(def)) stop("Unknown setting group: ", g)
    old <- ls$settings[[g]] %||% list(); new <- def[[g]]
    for (k in intersect(keep, names(old))) new[k] <- list(old[[k]])
    ch <- union(setdiff(names(new), names(old)), names(new)[vapply(names(new), function(k) !identical(new[[k]], old[[k]]), logical(1))])
    msg("%s: settings %s: %s", ls$site_name, g, if (length(ch)) paste(ch, collapse = ", ") else "no change")
    ls$settings[[g]] <- new
  }
  save_landscape(ls)
  invisible(ls)
}

#' @export
print.kinos_settings <- function(x, ...) {
  cat("kinos settings\n")
  for (g in names(x)) {
    v <- x[[g]]
    if (is.list(v)) cat(sprintf("  %-13s %s\n", g, paste(names(v), collapse = ", ")))
    else cat(sprintf("  %-13s %s\n", g, paste(format(v), collapse = ", ")))
  }
  invisible(x)
}

# Change one setting: a group (merged), a top-level value, or a uniquely named setting in a group
set_setting <- function(s, name, value) {
  if (name %in% names(s)) {
    if (is.list(s[[name]]) && is.list(value)) {
      bad <- setdiff(names(value), names(s[[name]]))
      if (length(bad)) stop("Unknown setting(s) in ", name, ": ", paste(bad, collapse = ", "))
      s[[name]] <- utils::modifyList(s[[name]], value, keep.null = TRUE)
    } else s[[name]] <- value
    return(s)
  }
  grp <- names(s)[vapply(s, function(g) is.list(g) && name %in% names(g), logical(1))]
  if (length(grp) == 0) stop("Unknown setting: ", name)
  if (length(grp) > 1) stop("Setting '", name, "' is in several groups (", paste(grp, collapse = ", "),
                            "); give it within its group, e.g. ", grp[1], " = list(", name, " = ...)")
  s[[grp]][name] <- list(value)
  s
}

kinos_defaults <- function() list(
  pixels = list(
    n_random = 1000,              # stratified random pixels (the late-melting tail included)
    max_random = 10000,           # ceiling of n_random: run time and memory of the later steps grow with it
    strata = list(elevation = 5, scd = 5, northness = 3),   # classes per stratification variable
    late_tail = list(quantile = 0.95, n = 100),             # separate stratum: latest-melting 5 % (snowbeds)
    thin_step = 3,                # random pixels only on every 3rd row and column (>= 90 m apart)
    n_clusters = 15,              # groups of similar pixels that share year anomalies
    cluster_xy_weight = 0.5,      # weight of location in the clustering
    cluster_scd_weight = 2,       # extra weight of snow-cover duration (melt timing) in the clustering
    forest_mask = "forest",       # "forest" (WorldCover forest left out), "treeline" (the land below an elevational
                                  # treeline left out; forest above it kept; "forest" where no treeline is found) or "none"
    water_mask = TRUE,            # water left out (FALSE: lake and sea ice are not what kinos was built or validated for)
    esalc_exclude = c(4, 5),      # further land-cover classes (snowman esalc) left out: cropland, built-up
    esalc_buffer_px = 1,          # also cells within this many pixels of those classes (mixed pixels)
    esalc_buffer_classes = NULL,  # classes buffered (NULL = all excluded classes)
    glacier_polygons = NULL,      # optional glacier outlines (file or sf); else the land-cover class
    glacier_buffer_m = 150,       # also exclude this far from an outline
    rare_snow_min_days = 1,       # keep cells without snowman's scd (snow too rare for its fit) where snow was seen on this many days a year (scd_raw); NULL: leave them out
    # the elevational treeline of forest_mask = "treeline" (find_treeline())
    treeline = list(mask = FALSE,         # (older setting; same as forest_mask = "treeline")
                    level = 0.5,          # line where the forest share falls to this fraction of the lowland share
                    margin_m = 25,        # line lowered by this much (tundra is rather kept than lost)
                    smooth_m = 300,       # hillside scale of the aspect
                    spatial = TRUE,       # the line may also tilt gently across the landscape
                    min_forest = 0.15,    # lowland forest share needed
                    max_width_m = 250,    # widest forest-tundra transition (10-90 %) accepted
                    max_forest_above = 0.05,  # most forest accepted among the land cells beyond the transition
                    min_tundra_share = 0.1,   # least share of the land above the line
                    # a climatic treeline, not patchy forest (plantations, clearings, remnants):
                    belt_m = 150,             # the forest belt just below the line, m
                    min_belt_ratio = 0.5,     # its forest share relative to the lowland share
                    block_km = 2,             # blocks of the (reported) consistency check
                    block_min_cells = 100,    # cells a block needs in the belt and beyond the transition
                    min_r2 = 0.1,             # McFadden R2 of the elevation-aspect model of the forest share
                    near_m = 150,             # radius of the forest-nearby test of the belt
                    near_share = 0.1,         # forest share within near_m that counts as forest nearby
                    min_belt_coverage = 0.8,  # share of the belt with forest nearby
                    min_polygon_m2 = 10000,   # smallest tundra polygon kept in tundra.gpkg
                    max_cells = 100000)       # cells used in the fit
  ),
  observations = list(
    qc_max_na = 0.9,              # scenes with more missing data are dropped
    qc_min_cert = 0.6,            # minimum mean classification confidence of a scene
    min_label_w = 0.2,            # observations with a smaller weight ((land + water + snow) / 100) are dropped
    use_geolocation = TRUE,       # use the geolocation check (snowman's; at old sites check_geolocation(): drop and shift scenes)
    geo_weight = NULL,            # e.g. 0.6: scale the weight of scenes tested by kinos by min(1, r0 / 0.6)
    shore_filter = TRUE,          # drop snow labels that look like wave splash at the shore (see prepare_observations)
    shore_px = 2,                 # shore band: cells within this many pixels of the sea
    shore_min_km2 = 1,            # smallest water body tested (water reaching the raster edge always is)
    shore_max_water_elev = 10,    # only water at sea level (m; its low 5 % of elevation): splash is a sea-shore
                                  # problem, not a lake one. NULL: all large water bodies
    shore_context_px = 6,         # the land behind the shore: land cells within this many pixels, outside the band
    shore_max_context_snow = 0.1  # splash if the land behind has less snow than this share (and the water is open)
  ),
  weather = list(
    source = "era5land",          # "era5land", "era5" or "rasters"
    years = NULL,                 # c(first, last) calendar year; NULL = from the start of the source to the last full year
    min_land = 0.5,               # ERA5: use only cells with at least this land fraction
    n_nearest = 2,                # if no valid cell overlaps the landscape: this many nearest valid cells
    buffer_km = 0,                # also use cells within this distance of the landscape
    lapse_rate = -0.0065,         # degC per m
    band_m = 25,                  # elevation band width (m)
    rain_snow_T = 1.0,            # degC, 50 % snow
    rain_snow_width = 0.6,        # degC, sharpness of the rain-snow transition
    memory_tau = list(snow = c(5, 20, 60, 180), pdd = c(5, 20, 60, 120), radpdd = 20, rain = 10,
                      abl = c(5, 20), sw = c(5, 20), vpd = c(5, 20)),
    bucket_ddf = c(2.5, 5),       # mm/degC/day, two simple degree-day snowpacks per band
    bucket_m_grid = exp(seq(log(0.02), log(5), length.out = 31)),  # pixel accumulation multipliers tried
    bucket_f_grid = c(0.5, 0.8, 1, 1.5, 2.5, 3.5, 5, 7),          # pixel melt factors tried (mm/degC/day)
    spinup_days = 240,            # weather before the first hydrological year (memories, snowpacks)
    dewpoint = TRUE,              # download the 2 m dewpoint (Td) and keep the daily vapour pressure deficit (VPD)
    wind = TRUE,                  # download the 10 m wind (U, V, speed WS, drift potential DU, DV): wind_climate(), wind shelter
    humidity = "auto",            # humidity in the daily model (dewpoint, dryness, positive-dewpoint memories): TRUE, FALSE or "auto" (when Td is there)
    ablation_sw_grid = c(0, 0.5, 1, 2, 4, 8),   # snow loss by sunshine (per 100 W/m2), chosen per landscape (choose_ablation)
    ablation_vpd_grid = c(0, 5),                # snow loss by dry air (per kPa of vapour pressure deficit)
    ablation_T_scale = 4,         # degC: below 0 degC that loss fades as exp(T / ablation_T_scale)
    ablation_min_gain = 0.01,     # relative Brier gain needed to use it rather than degree days alone
    ablation_pixels = 200,        # pixels sampled to choose it
    dewpoint_lapse = -0.002,      # degC per m, dewpoint change with elevation
    phase = "air",                # rain-snow split by "air" temperature or by an approximate "wetbulb" temperature (needs Td)
    dew_tau = c(5, 20)            # memories (days) of positive dewpoint degree days (condensation on snow)
  ),
  season = list(
    regime = "auto",              # "auto", "seasonal" or "aseasonal"
    hydro_start_month = "auto",   # "auto" or a month (9 = year from 1 Sep, named by the year it ends in)
    min_snowy_share = 0.05,
    min_melt_share = 0.5,
    min_amplitude = 0.5,
    aseasonal_ell = 5
  ),
  model = list(
    n_folds = 6,                  # year blocks for out-of-fold prediction
    lgb_params = list(objective = "cross_entropy", learning_rate = 0.05, num_leaves = 63,
                      min_data_in_leaf = 100, feature_fraction = 0.8, bagging_fraction = 0.8,
                      bagging_freq = 5, lambda_l2 = 1, verbose = -1),
    max_rounds = 3000,
    early_stop = 50,
    fold_spread = FALSE,          # TRUE: also run every fold model for every year (spread = uncertainty)
    sensor_correction = FALSE,    # experimental: observations as offsets from what OLI would see (see sensor_effects())
    sensor_min_scenes = 8,        # usable scenes of each sensor needed to estimate a pair
    sensor_min_scene_obs = 30,    # transition observations a scene needs to be used
    sensor_pairs = list(          # sensor group = list(compared with, years both imaged the landscape)
      OLI2 = list(ref = "OLI", years = c(2022, 2100)),
      ETM = list(ref = "OLI", years = c(2013, 2022)),
      TM = list(ref = "ETM", years = c(1999, 2011)))
  ),
  assim = list(
    ell_knots = c(1, 91, 122, 152, 182, 366),   # day of the hydrological year
    ell_values = c(5, 5, 15, 15, 25, 25),       # time scale (days) of the corrections
    sd = c(landscape = 1.5, cluster = 1.0, pixel = 0.8),
    sd_scene = 0.5,
    robust = list(dev_thresh = 0.4, support_ratio = 0.4, support_min_days = 10,
                  unsupported_weight = 0.1, isolated_weight = 0.5),
    n_iter = 25,
    tune_pixel_sd = c(0.8, 1.6, 3.2, 6.4, 12.8),
    tune_ell_scale = c(0.125, 0.25, 0.5, 1, 2),
    tune_n_years = 15,            # years used for tuning (a random subset; NULL = all)
    fixed = NULL,
    holdout_obs = 0.10,
    holdout_scenes = 0.10,
    n_samples = 0,                # e.g. 20: draws of the corrections for the uncertainty of the annual metrics
    melt_from_day = 182,
    melt_bound_max_shift = 20
  ),
  scene_qc = list(enabled = TRUE, z = 3, min_days = 5, min_scene_dev = 0.25, corroborate_days = 20,
                  min_influence = 0.5, max_per_year = 2),
  metrics = list(min_run_days = 10,
                 # snow_continuity(): snow-free spells of >= thaw_days inside the season count as thaws;
                 # pixel classes continuous (cont >= continuous, < max_thaws thaws, <= outside of the snow days
                 # outside the season), intermittent (cont >= intermittent), ephemeral
                 continuity = list(thaw_days = 3, continuous = 0.9, intermittent = 0.7, max_thaws = 1, outside = 0.2)),
  trends = list(periods = NULL,  # NULL = the full weather period and the Landsat period
                # persistence classes by the share of years the snow survives the summer:
                # seasonal 0, occasionally persistent (0, frequent], frequently persistent (frequent, perennial),
                # perennial >= perennial
                persistence = c(frequent = 0.2, perennial = 0.8),
                # most years without a lasting snow season for melt-out and onset trends (snow-day trends
                # are kept: a snowless year is 0 snow days, not missing)
                max_absent = 0),
  maps = list(metrics = c("sdd", "onset", "scd"),
              method = "per_year",          # "per_year" (one model per year) or "lowrank" (mean map + n_components patterns)
              n_components = 8,
              series = "combined",          # "combined" (model before the images, offset-adjusted) or "raw"
              n_rounds = 200, buffer_px = 0,
              sea_min_km2 = 10,             # water areas this large (or reaching the raster edge) count as sea for the distance predictor
              sea_polygons = NULL,          # optional sea polygons or coastline (file or sf) when the sea lies outside the raster
              sea_max_km = 50),             # the distance predictor is capped here
  # assess_reliability(): which outputs are reported. The daily model is reliable for a metric when the
  # yearly anomalies of its out-of-fold metric correlate with the image-pinned reconstruction at least
  # min_model_r (over >= min_eval_years years); otherwise no hindcast, and the reconstruction only where
  # images bracket the melt (onset) within max_bracket_days, snow days only in years with >= scd_min_scenes
  # scenes. Onset and melt-out are left out where more than max_ephemeral_share of the landscape is ephemeral.
  reliability = list(enabled = TRUE, min_model_r = 0.7, min_eval_years = 8, max_bracket_days = 20,
                     scd_min_scenes = 12, min_dense_share = 0.75, max_ephemeral_share = 0.5,
                     drop_ephemeral_pixels = FALSE),
  threads = default_threads(),
  seed = 1L
)
