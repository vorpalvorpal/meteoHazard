#' Calculate Thermal Work Limit (TWL)
#'
#' Calculates the maximum sustainable metabolic rate (W/m^2) that
#' well-hydrated, acclimatised individuals can maintain in a specific
#' thermal environment. Based on the Brake & Bates (2002) methodology.
#'
#' Weather parameters (`temp`, `wind_speed`, `RH`, `direct_solar`,
#' `diffuse_solar`, `pressure`) that are not supplied are automatically
#' retrieved from the [Open-Meteo API](https://open-meteo.com/) using the
#' provided `datetime`, `latitude` and `longitude`. An internet connection
#' is required for auto-fetching.
#'
#' @section Wind height:
#' The heat balance uses wind at body level (~1 m). Wind measured at height
#' `z` (m) is corrected to body level with a logarithmic wind profile with
#' roughness length z0 = 0.01 m (open terrain):
#' `v_1m = v_z * ln(1 / z0) / ln(z / z0)`. The factor is ≈ 0.667 for
#' `z = 10` and ≈ 0.869 for `z = 2`.
#'
#' * Wind fetched from Open-Meteo (`wind_speed = NULL`) is `wind_speed_10m`
#'   and is always corrected from 10 m (`wind_height` is ignored, with a
#'   warning).
#' * Supplied `wind_speed` is corrected from `wind_height` when given. Pass
#'   `wind_height = 10` for forecast / reanalysis wind (BOM, Open-Meteo,
#'   `meteoTidy::met_wide()`), which is conventionally 10 m wind, and the
#'   anemometer height for station wind (e.g. `2` for a 2 m mast).
#' * With `wind_height = NULL` (the default), supplied `wind_speed` is taken
#'   to be already at body level and is not corrected (the behaviour of
#'   earlier versions). Passing 10 m wind this way overstates wind cooling
#'   and so overstates TWL.
#'
#' After correction, wind speed is constrained to 0.2--4.0 m/s (the range
#' recommended by Brake & Bates).
#'
#' @param datetime POSIXct datetime vector (required).
#' @param latitude Latitude in decimal degrees (required).
#' @param longitude Longitude in decimal degrees (required).
#' @param temp Dry bulb air temperature in degrees Celsius, or `NULL` to
#'   fetch from Open-Meteo.
#' @param wind_speed Wind speed in m/s, or `NULL` to fetch from Open-Meteo.
#'   See the *Wind height* section and `wind_height`.
#' @param RH Relative humidity in percent, or `NULL` to fetch from
#'   Open-Meteo.
#' @param direct_solar Direct beam solar radiation in W/m^2, or `NULL` to
#'   fetch from Open-Meteo.
#' @param diffuse_solar Diffuse sky solar radiation in W/m^2, or `NULL` to
#'   fetch from Open-Meteo. Where either component is negative (Open-Meteo's
#'   dawn hours can give e.g. direct 85, diffuse -62 W/m^2) the two are
#'   rebalanced keeping their sum (the negative one set to 0 and folded into the
#'   other, floored at 0), with one message of class
#'   `meteoHazard_input_adjusted`; only a sum below -5 W/m^2 errors.
#' @param pressure Barometric pressure in hPa (or kPa if `convert_pressure =
#'   FALSE`), or `NULL` to fetch from Open-Meteo.
#' @param wet_bulb Natural (unventilated) wet bulb temperature in degrees
#'   Celsius, or `NULL` (the default) to estimate it from `temp`, `RH`,
#'   `pressure`, `wind_speed`, and `globe_temp`.
#' @param albedo Ground albedo (0--1). `NULL` (default) uses the albedo of
#'   `surface`; a number overrides it.
#' @param surface Ground surface: `"asphalt"` (default), `"bare_soil"`, or a
#'   [ground_surface()] object. Sets the albedo, emissivity and ground heat
#'   flux fraction used for the ground surface temperature and the globe's
#'   long- and short-wave exchange with the ground.
#' @param Icl Intrinsic clothing thermal resistance in clo. Default 0.6.
#' @param icl Clothing vapour permeation efficiency (0--1). Default 0.45.
#' @param max_core_temp Maximum acceptable core temperature in degrees Celsius.
#'   Default 38.2.
#' @param max_sweat_rate Maximum acceptable sweat rate in kg/(m^2.hr).
#'   Default 0.67.
#' @param convert_pressure If `TRUE` (the default), converts **user-supplied**
#'   pressure from hPa to kPa. API-fetched pressure (Open-Meteo
#'   `surface_pressure`) is always converted hPa→kPa regardless of this flag.
#' @param verbose If `TRUE` (the default), show progress and diagnostic
#'   messages.
#' @param wind_height Height (m) at which the supplied `wind_speed` was
#'   measured, used to correct it to body level (~1 m); see the *Wind height*
#'   section. Numeric (or a \pkg{units} length) of length 1 or
#'   `length(datetime)`, recycled with `wind_speed`, so one call can mix wind
#'   from different sources. Values must be finite and greater than the
#'   roughness length (0.01 m); an `NA` height is a missing input, so that
#'   row's TWL is `NA` (see *Missing values*; before 0.4.0 an `NA` height
#'   beside a known wind was an error). Use `10` for forecast (10 m) wind and the anemometer height for
#'   station wind. `NULL` (the default) applies no correction to supplied wind.
#'   Ignored (with a warning) when `wind_speed` is `NULL`.
#'
#' @return A \pkg{units} vector of TWL values in W/m^2 (a genuine physical
#'   quantity). Use [categorise_twl()] / [twl_colour()] (both units-aware) to
#'   map it to zones, or `units::drop_units()` for a bare numeric.
#'
#' @section Missing values:
#' `NULL` and `NA` mean different things. A `NULL` weather argument is fetched
#' from Open-Meteo; an `NA` element of a supplied vector is a missing input
#' and is never fetched. A row with `NA` in any per-row input (`datetime`,
#' `latitude`, `longitude`, the six weather inputs, a used `wind_height`, or a
#' supplied `wet_bulb`) returns `NA` TWL for that row only; every other row is
#' computed exactly as with complete data (rows are independent). One summary
#' warning of class `meteoHazard_missing_input` is issued per call, so callers
#' need not pre-filter complete rows. Non-missing invalid values (RH outside
#' `[0, 100]`, negative wind or radiation, non-positive pressure, ...) still
#' error.
#'
#' @section Units:
#' The dimensional weather inputs (`temp` degC, `wind_speed` m/s, `wind_height`
#' m, `direct_solar`
#' / `diffuse_solar` W/m^2, `pressure`, `wet_bulb` degC) and `max_core_temp`
#' (degC) may each be supplied as a bare numeric in the documented unit or as a
#' \pkg{units} object, which is converted automatically (a dimensionally
#' incompatible unit is an error). `RH` is a percentage and is taken as-is. A
#' units-tagged `pressure` is converted to kPa directly, bypassing the
#' `convert_pressure` hPa/kPa flag (which only governs bare pressure input).
#'
#' @details
#' TWL categories (from Brake & Bates 2002):
#' \itemize{
#'   \item > 220 W/m^2: Unrestricted work
#'   \item 140--220 W/m^2: Acclimatisation zone
#'   \item 115--140 W/m^2: Buffer zone
#'   \item < 115 W/m^2: Withdrawal required
#' }
#'
#' @references
#' Brake, D.J. and Bates, G.P. (2002) Limiting Metabolic Rate (Thermal Work
#' Limit) as an Index of Thermal Stress. Applied Occupational and Environmental
#' Hygiene, 17:3, 176-186.
#'
#' @export
generate_twl <- function(datetime,
                         latitude,
                         longitude,
                         temp = NULL,
                         wind_speed = NULL,
                         RH = NULL,
                         direct_solar = NULL,
                         diffuse_solar = NULL,
                         pressure = NULL,
                         wet_bulb = NULL,
                         albedo = NULL,
                         surface = "asphalt",
                         Icl = 0.6,
                         icl = 0.45,
                         max_core_temp = 38.2,
                         max_sweat_rate = 0.67,
                         convert_pressure = TRUE,
                         verbose = TRUE,
                         wind_height = NULL) {
  # --- Input validation (runs BEFORE any API call) ---
  # All range checks use na.rm = TRUE so NA values propagate rather than error.
  n <- length(datetime)

  if (!inherits(datetime, "POSIXct") || n < 1L) {
    cli::cli_abort(
      "`datetime` must be a POSIXct vector with at least one element.",
      class = "meteoHazard_input_error"
    )
  }

  # latitude / longitude: numeric, length 1 or n, valid range
  for (arg_name in c("latitude", "longitude")) {
    val <- get(arg_name)
    vlen <- length(val)
    if (!is.numeric(val) || !(vlen == 1L || vlen == n)) {
      cli::cli_abort(
        "`{arg_name}` must be numeric with length 1 or length(datetime) ({n}).",
        class = "meteoHazard_input_error"
      )
    }
  }
  if (any(latitude < -90 | latitude > 90, na.rm = TRUE)) {
    cli::cli_abort(
      "`latitude` values must be in [-90, 90].",
      class = "meteoHazard_input_error"
    )
  }
  if (any(longitude < -180 | longitude > 180, na.rm = TRUE)) {
    cli::cli_abort(
      "`longitude` values must be in [-180, 180].",
      class = "meteoHazard_input_error"
    )
  }

  # --- Normalise dimensional weather inputs (bare = documented unit; units =
  # converted, erroring on a dimensional mismatch). NULL means "fetch from API"
  # and is resolved later as bare canonical-unit data. RH (%) stays plain. A
  # units-tagged pressure is converted to kPa here; a bare pressure keeps the
  # hPa/kPa convert_pressure semantics applied further below.
  if (!is.null(temp))          temp          <- .drop_to(temp, "degree_C", arg = "temp")
  if (!is.null(wind_speed))    wind_speed    <- .drop_to(wind_speed, "m/s", arg = "wind_speed")
  if (!is.null(direct_solar))  direct_solar  <- .drop_to(direct_solar, "W/m^2", arg = "direct_solar")
  if (!is.null(diffuse_solar)) diffuse_solar <- .drop_to(diffuse_solar, "W/m^2", arg = "diffuse_solar")
  if (!is.null(wet_bulb))      wet_bulb      <- .drop_to(wet_bulb, "degree_C", arg = "wet_bulb")
  pressure_was_units <- inherits(pressure, "units")
  if (pressure_was_units)      pressure      <- .drop_to(pressure, "kPa", arg = "pressure")
  max_core_temp <- .drop_to(max_core_temp, "degree_C", arg = "max_core_temp")

  # Per-observation weather args: numeric, length 1 or n, range constraints
  weather_args <- list(
    temp          = temp,
    wind_speed    = wind_speed,
    RH            = RH,
    direct_solar  = direct_solar,
    diffuse_solar = diffuse_solar,
    pressure      = pressure,
    wet_bulb      = wet_bulb
  )
  for (arg_name in names(weather_args)) {
    val <- weather_args[[arg_name]]
    if (is.null(val)) next # NULL means fetch from API; validated later
    vlen <- length(val)
    if (!is.numeric(val) || !(vlen == 1L || vlen == n)) {
      cli::cli_abort(
        "`{arg_name}` must be numeric with length 1 or length(datetime) ({n}).",
        class = "meteoHazard_input_error"
      )
    }
  }
  if (!is.null(RH) && any(RH < 0 | RH > 100, na.rm = TRUE)) {
    cli::cli_abort("`RH` values must be in [0, 100].", class = "meteoHazard_input_error")
  }
  if (!is.null(wind_speed) && any(wind_speed < 0, na.rm = TRUE)) {
    cli::cli_abort("`wind_speed` values must be >= 0.", class = "meteoHazard_input_error")
  }
  # wind_height: the measurement height of the SUPPLIED wind_speed. Only
  # meaningful when wind_speed is supplied; API wind is always 10 m.
  if (!is.null(wind_height)) {
    # A bare all-NA logical (e.g. `NA`) is accepted as numeric NA.
    if (is.logical(wind_height) && all(is.na(wind_height))) {
      wind_height <- as.numeric(wind_height)
    }
    wind_height <- .drop_to(wind_height, "m", arg = "wind_height")
    if (is.null(wind_speed)) {
      cli::cli_warn(
        c("`wind_height` is ignored because `wind_speed` is fetched from Open-Meteo.",
          "i" = "Open-Meteo wind is always corrected from {TWL_CONSTANTS$OPENMETEO_WIND_HEIGHT} m."),
        class = "meteoHazard_input_warning"
      )
      wind_height <- NULL
    } else {
      .check_wind_height(wind_height, wind_speed, n)
    }
  }
  if (!is.null(pressure) && any(pressure <= 0, na.rm = TRUE)) {
    cli::cli_abort("`pressure` values must be > 0.", class = "meteoHazard_input_error")
  }

  # Scalar parameters. The is.na() guard comes before the range comparison so a
  # missing value yields the classed error rather than R's "missing value where
  # TRUE/FALSE needed".
  if (!is.null(albedo) && (!is.numeric(albedo) || length(albedo) != 1L ||
    is.na(albedo) || albedo < 0 || albedo > 1)) {
    cli::cli_abort("`albedo` must be a single numeric value in [0, 1].", class = "meteoHazard_input_error")
  }
  surface <- .as_ground_surface(surface)
  if (!is.numeric(icl) || length(icl) != 1L || is.na(icl) || icl < 0 || icl > 1) {
    cli::cli_abort("`icl` must be a single numeric value in [0, 1].", class = "meteoHazard_input_error")
  }
  if (!is.numeric(Icl) || length(Icl) != 1L || is.na(Icl) || Icl < 0) {
    cli::cli_abort("`Icl` must be a single numeric value >= 0.", class = "meteoHazard_input_error")
  }
  if (!is.numeric(max_sweat_rate) || length(max_sweat_rate) != 1L ||
    is.na(max_sweat_rate) || max_sweat_rate <= 0) {
    cli::cli_abort("`max_sweat_rate` must be a single numeric value > 0.", class = "meteoHazard_input_error")
  }
  if (!is.numeric(max_core_temp) || length(max_core_temp) != 1L || !is.finite(max_core_temp)) {
    cli::cli_abort("`max_core_temp` must be a single finite numeric value.", class = "meteoHazard_input_error")
  }

  # --- Record whether pressure will be API-fetched (affects unit conversion) ---
  pressure_from_api <- is.null(pressure)

  # --- Determine which weather fields need fetching ---
  # Note: wind_speed_10m from Open-Meteo is at 10 m height; it is corrected
  # to body level (~1 m) below using a log-profile wind correction.
  field_map <- c(
    temp          = "temperature_2m",
    wind_speed    = "wind_speed_10m",
    RH            = "relative_humidity_2m",
    direct_solar  = "direct_radiation",
    diffuse_solar = "diffuse_radiation",
    pressure      = "surface_pressure"
  )

  needs_fetch <- vapply(
    list(temp, wind_speed, RH, direct_solar, diffuse_solar, pressure),
    is.null, logical(1)
  )
  names(needs_fetch) <- names(field_map)
  fields_needed <- field_map[needs_fetch]

  # Track whether wind_speed came from the API (needs height correction)
  wind_from_api <- is.null(wind_speed)

  if (length(fields_needed) > 0L) {
    if (verbose) {
      cli_alert_info(
        "Fetching missing weather data: {paste(names(fields_needed), collapse = ', ')}"
      )
    }
    api_data <- fetch_openmeteo(
      datetime, latitude, longitude, unname(fields_needed),
      verbose = verbose
    )
    if (is.null(temp)) temp <- api_data[["temperature_2m"]]
    if (is.null(wind_speed)) wind_speed <- api_data[["wind_speed_10m"]]
    if (is.null(RH)) RH <- api_data[["relative_humidity_2m"]]
    if (is.null(direct_solar)) direct_solar <- api_data[["direct_radiation"]]
    if (is.null(diffuse_solar)) diffuse_solar <- api_data[["diffuse_radiation"]]
    if (is.null(pressure)) pressure <- api_data[["surface_pressure"]]
  }

  # Recycle any length-1 user scalars to n_obs so all vectors are coherent.
  # API-fetched vectors are already length n; rep_len() is a no-op for them.
  n_obs <- length(datetime)
  temp <- rep_len(temp, n_obs)
  wind_speed <- rep_len(wind_speed, n_obs)
  RH <- rep_len(RH, n_obs)
  direct_solar <- rep_len(direct_solar, n_obs)
  diffuse_solar <- rep_len(diffuse_solar, n_obs)
  pressure <- rep_len(pressure, n_obs)
  if (!is.null(wet_bulb)) wet_bulb <- rep_len(wet_bulb, n_obs)

  # Negative radiation components (Open-Meteo dawn hours, supplied or
  # fetched): rebalance keeping direct + diffuse; error only when the total is
  # clearly negative. See .rebalance_radiation().
  rb <- .rebalance_radiation(direct_solar, diffuse_solar, fn = "generate_twl",
                             direct_name = "direct_solar",
                             diffuse_name = "diffuse_solar")
  direct_solar  <- rb$direct
  diffuse_solar <- rb$diffuse

  if (verbose) {
    cli_h1("TWL Calculation")
    cli_alert_info("Processing {n_obs} observation{?s}")
  }

  # Constants
  LR <- 16.5
  lambda <- TWL_CONSTANTS$LATENT_HEAT_TWL_KJ # 2430 kJ/kg at skin temp ~30 °C [ASHRAE Eq. 14]

  # Unit conversions
  # API-fetched pressure is always in hPa (Open-Meteo surface_pressure) and
  # must be divided by 10 to get kPa.  User-supplied pressure is divided by 10
  # only when convert_pressure = TRUE (i.e. the user passed hPa, not kPa).
  # A units-tagged pressure was already converted to kPa above, so skip the
  # bare-numeric hPa->kPa conversion in that case.
  if (!pressure_was_units) {
    if (pressure_from_api) {
      pressure <- pressure / 10
    } else if (convert_pressure) {
      pressure <- pressure / 10
    }
  }

  # Apply log-profile wind height correction. Brake & Bates use wind at body
  # level (~1 m). Open-Meteo supplies wind_speed_10m (at 10 m), so API wind is
  # always corrected from 10 m; supplied wind is corrected from `wind_height`
  # when given (NULL = already at body level, no correction). With roughness
  # length z0 = 0.01 m:
  #   v_1m = v_z * ln(1/z0) / ln(z/z0)   (z = 10 -> 0.667; z = 2 -> 0.869)
  if (wind_from_api) {
    wind_height <- TWL_CONSTANTS$OPENMETEO_WIND_HEIGHT
  }
  if (!is.null(wind_height)) {
    wind_height <- rep_len(wind_height, n_obs)
    height_factor <- .wind_height_factor(wind_height)
    wind_speed <- wind_speed * height_factor
    heights <- sort(unique(wind_height[!is.na(wind_height)]))
    if (verbose && length(heights) > 0L) {
      source_lbl <- if (wind_from_api) "Open-Meteo" else "supplied"
      corr_lbl <- paste0(
        heights, " m -> ", TWL_CONSTANTS$BODY_HEIGHT, " m (factor ",
        round(.wind_height_factor(heights), 3), ")",
        collapse = "; "
      )
      cli_alert_info("Applied wind height correction to {source_lbl} wind: {corr_lbl}")
    }
  }

  # Rows with a missing per-row input return NA (see @section Missing values).
  # An NA wind_height has already made that row's corrected wind_speed NA.
  miss <- .missing_rows(n_obs, datetime, latitude, longitude, temp, wind_speed,
                        RH, direct_solar, diffuse_solar, pressure, wet_bulb)

  # Constrain wind speed to valid range (Brake & Bates recommend 0.2-4.0 m/s)
  wind_speed_orig <- wind_speed
  wind_speed <- pmax(0.2, pmin(4.0, wind_speed))
  n_capped <- sum(wind_speed_orig != wind_speed, na.rm = TRUE)
  if (verbose && n_capped > 0) {
    cli_alert_warning(
      "{n_capped} wind speed value{?s} constrained to [0.2, 4.0] m/s range"
    )
  }

  # Calculate solar position
  if (verbose) cli_alert("Calculating solar position...")
  solar_pos <- calculate_solar_position(datetime, latitude, longitude)

  # Calculate globe temperature
  if (verbose) cli_alert("Calculating globe temperature...")
  globe_temp <- calculate_globe_temp(
    temp, wind_speed, direct_solar, diffuse_solar,
    solar_pos$zenith, albedo,
    verbose = verbose, surface = surface
  )

  # Mean radiant temperature from globe temperature — ISO 7726 formula.
  # For a 150 mm black globe (emissivity 0.95):
  #   trad = ((Tg+273.15)^4 + 1.1e8 * V^0.6 / (emiss * D^0.4) * (Tg - ta))^0.25 - 273.15
  # where D = 0.15 m, emiss = 0.95, V = wind speed (m/s), ta = air temp (°C).
  trad <- ((globe_temp + 273.15)^4 +
    (1.1e8 / (0.95 * 0.15^0.4)) * wind_speed^0.6 * (globe_temp - temp))^0.25 - 273.15

  # Psychrometric calculations
  if (verbose) cli_alert("Calculating psychrometric variables...")
  es <- calc_sat_vp(temp)
  pa <- (RH / 100) * es
  temp_dewpoint <- calc_dew_point(temp, RH)

  # Natural wet bulb temperature
  if (is.null(wet_bulb)) {
    if (verbose) cli_alert("Calculating natural wet bulb temperature...")
    wet_bulb <- calculate_natural_wet_bulb(
      temp, RH, pressure, wind_speed, globe_temp,
      verbose = verbose, show_progress = FALSE
    )
  } else {
    if (verbose) cli_alert("Using supplied wet bulb temperature.")
  }

  # Solve for TWL
  if (verbose) cli_alert("Computing TWL...")

  pb_id <- NULL
  if (verbose && n_obs > 100) {
    pb_id <- cli_progress_bar("Computing TWL", total = n_obs)
  }

  TWL <- pmap_dbl(
    list(
      temp, wind_speed, RH, direct_solar, diffuse_solar,
      pressure, pa, temp_dewpoint,
      wet_bulb, globe_temp, trad, seq_len(n_obs)
    ),
    function(temp, wind_speed, RH, direct_solar, diffuse_solar,
             pressure, pa, temp_dewpoint,
             wet_bulb, globe_temp, trad, idx) {
      if (verbose && n_obs > 100) {
        cli_progress_update(id = pb_id, set = idx)
      }

      # Return NA if any per-row input is missing (incl. datetime / location)
      if (is.na(temp) || is.na(wind_speed) || is.na(RH) ||
        is.na(direct_solar) || is.na(diffuse_solar) || is.na(pressure) ||
        miss[idx]) {
        return(NA_real_)
      }

      # Solve for this point
      result <- solve_twl_single(
        temp, wind_speed, RH, direct_solar, diffuse_solar,
        pressure, pa, temp_dewpoint,
        wet_bulb, globe_temp, trad,
        max_core_temp, max_sweat_rate,
        Icl, icl, LR, lambda,
        index = if (verbose) idx else NULL
      )

      # Apply withdrawal limits
      if (!is.na(result)) {
        # DB > 44 degrees C withdrawal limit
        if (temp > 44) {
          result <- min(result, 115)
        }

        # WB > 32 degrees C withdrawal limit
        if (!is.na(wet_bulb) && wet_bulb > 32) {
          result <- min(result, 115)
        }

        # Upper-bound clamp only: the solver guarantees result >= TWL_FLOOR
        # (60 W/m^2), so the lower branch is unreachable and has been removed.
        if (verbose && result > 400) {
          cli_alert_warning(
            "Observation {idx}: TWL ({round(result, 1)} W/m\u00b2) above 400, constrained to ceiling"
          )
        }
        result <- min(result, TWL_CONSTANTS$TWL_CEILING)
      }

      result
    }
  )

  if (verbose && n_obs > 100) {
    cli_progress_done(id = pb_id)
  }

  # Summary statistics
  if (verbose) {
    n_valid <- sum(!is.na(TWL))
    n_invalid <- sum(is.na(TWL))

    if (n_valid > 0) {
      twl_range <- range(TWL, na.rm = TRUE)
      twl_mean <- mean(TWL, na.rm = TRUE)

      cli_alert_success(
        "TWL calculation complete: {n_valid} valid result{?s}, {n_invalid} invalid"
      )
      cli_alert_info(
        "TWL range: [{round(twl_range[1], 1)}, {round(twl_range[2], 1)}] W/m\u00b2, mean: {round(twl_mean, 1)} W/m\u00b2"
      )

      # Categorise results
      n_withdrawal <- sum(TWL < 115, na.rm = TRUE)
      n_buffer <- sum(TWL >= 115 & TWL < 140, na.rm = TRUE)
      n_acclimatisation <- sum(TWL >= 140 & TWL < 220, na.rm = TRUE)
      n_unrestricted <- sum(TWL >= 220, na.rm = TRUE)

      cli_h2("TWL Categories")
      cli_ul(c(
        "Withdrawal (<115 W/m\u00b2): {n_withdrawal} ({round(100*n_withdrawal/n_valid, 1)}%)",
        "Buffer (115-140 W/m\u00b2): {n_buffer} ({round(100*n_buffer/n_valid, 1)}%)",
        "Acclimatisation (140-220 W/m\u00b2): {n_acclimatisation} ({round(100*n_acclimatisation/n_valid, 1)}%)",
        "Unrestricted (>=220 W/m\u00b2): {n_unrestricted} ({round(100*n_unrestricted/n_valid, 1)}%)"
      ))

      if (n_withdrawal > 0) {
        cli_alert_warning(
          "{n_withdrawal} observation{?s} in withdrawal zone"
        )
      }
    } else {
      cli_alert_danger("No valid TWL results calculated")
    }
  }

  TWL[miss] <- NA_real_
  .warn_missing_rows(miss, "generate_twl")

  # TWL is a genuine physical quantity -> return as a units object (W/m^2).
  units::set_units(TWL, "W/m2")
}

# Log-profile factor that scales wind measured at height `z` (m) to body
# height: ln(BODY_HEIGHT / z0) / ln(z / z0). Vectorised; NA in, NA out.
.wind_height_factor <- function(z) {
  z0 <- TWL_CONSTANTS$WIND_Z0
  log(TWL_CONSTANTS$BODY_HEIGHT / z0) / log(z / z0)
}

# Validate a (bare numeric, metres) `wind_height` against the supplied
# `wind_speed`: numeric, length 1 or n, and each non-NA value finite and > z0.
.check_wind_height <- function(wind_height, wind_speed, n) {
  z0 <- TWL_CONSTANTS$WIND_Z0
  hlen <- length(wind_height)
  if (!is.numeric(wind_height) || !(hlen == 1L || hlen == n)) {
    cli::cli_abort(
      "`wind_height` must be numeric with length 1 or length(datetime) ({n}).",
      class = "meteoHazard_input_error"
    )
  }
  # An NA height is a missing input (that row's TWL is NA; generate_twl()
  # warns once), not an error.
  h <- rep_len(wind_height, n)
  h_ok <- h[!is.na(h)]
  if (any(!is.finite(h_ok) | h_ok <= z0)) {
    cli::cli_abort(
      "`wind_height` values must be finite and greater than the roughness length ({z0} m).",
      class = "meteoHazard_input_error"
    )
  }
  invisible(TRUE)
}
