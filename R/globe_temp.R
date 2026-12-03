#' Convective heat transfer coefficient of the modelled globe
#'
#' Sphere correlation `Nu = 2 + 0.6 Re^0.5 Pr^0.33` (Kuehn & Goldstein),
#' `hc = Nu * k / D`, with wind floored at 0.2 m/s. Shared by
#' [solve_globe_temp()] and `.mean_radiant_temp()` so the two stay consistent.
#'
#' @param wind_speed Wind speed in m/s (vectorised).
#' @return Coefficient in W/(m^2 K).
#' @keywords internal
.globe_convection_coef <- function(wind_speed) {
  D <- TWL_CONSTANTS$GLOBE_DIAMETER
  wind_speed <- pmax(wind_speed, 0.2)
  Re <- wind_speed * D / TWL_CONSTANTS$AIR_KINEMATIC_VISCOSITY
  Pr <- 0.71
  Nu <- 2 + 0.6 * sqrt(Re) * Pr^0.33
  # Air thermal conductivity 0.028 W/(m K): Brake 2001, Whillier Table 1 / BB p.470
  Nu * TWL_CONSTANTS$AIR_THERMAL_CONDUCTIVITY / D
}

#' Mean radiant temperature from globe temperature
#'
#' Inverts the globe's own heat balance with the same convective coefficient
#' the globe solve used: `Tmrt^4 = Tg^4 + hc / (eps sigma) * (Tg - Ta)`
#' (kelvin in the fourth powers).
#'
#' @param globe_temp Globe temperature in degrees Celsius.
#' @param temp Air temperature in degrees Celsius.
#' @param wind_speed Wind speed in m/s.
#' @return Mean radiant temperature in degrees Celsius; `NA` in gives `NA` out.
#' @keywords internal
.mean_radiant_temp <- function(globe_temp, temp, wind_speed) {
  k <- TWL_CONSTANTS$ABS_ZERO
  eps_sigma <- TWL_CONSTANTS$GLOBE_EMISSIVITY * TWL_CONSTANTS$STEFAN_BOLTZMANN
  tg_k <- globe_temp + k
  (tg_k^4 + .globe_convection_coef(wind_speed) / eps_sigma * (globe_temp - temp))^0.25 - k
}

#' Solve globe temperature for a single observation
#'
#' Uses Newton's method to find the equilibrium globe temperature by
#' balancing solar absorption, radiative exchange, and convective
#' heat transfer.
#'
#' @param temp Air temperature in degrees Celsius.
#' @param wind_speed Wind speed in m/s.
#' @param direct_solar Direct radiation on a horizontal plane in W/m^2.
#' @param diffuse_solar Diffuse sky solar radiation in W/m^2.
#' @param zenith Solar zenith angle in degrees.
#' @param albedo Ground albedo (0--1). `NULL` (default) uses the albedo of
#'   `surface`; otherwise it overrides it.
#' @param index Observation index for warnings (optional).
#' @param surface A [ground_surface()] object.
#'
#' @return Globe temperature in degrees Celsius.
#' @keywords internal
solve_globe_temp <- function(temp, wind_speed, direct_solar, diffuse_solar,
                             zenith, albedo = NULL, index = NULL,
                             surface = ground_surface()) {
  if (!is.null(albedo)) surface$albedo <- albedo
  # Physical constants (shared via TWL_CONSTANTS)
  STEFAN_BOLTZMANN <- TWL_CONSTANTS$STEFAN_BOLTZMANN
  ABS_ZERO <- TWL_CONSTANTS$ABS_ZERO
  GLOBE_DIAMETER <- TWL_CONSTANTS$GLOBE_DIAMETER
  GLOBE_EMISSIVITY <- TWL_CONSTANTS$GLOBE_EMISSIVITY

  # Ensure minimum wind speed
  wind_speed <- max(wind_speed, 0.2)

  hc_globe <- .globe_convection_coef(wind_speed)

  # Direct beam on sphere (projected area / surface area = 0.25), from the
  # direct-normal irradiance recovered from the horizontal direct radiation
  direct_absorbed <- 0.25 * .direct_normal(direct_solar, zenith) * GLOBE_EMISSIVITY

  # Diffuse from sky (hemisphere view factor ~0.5)
  diffuse_absorbed <- 0.5 * diffuse_solar * GLOBE_EMISSIVITY

  # Reflected from ground (hemisphere view factor ~0.5)
  total_horizontal <- direct_solar + diffuse_solar
  reflected_absorbed <- 0.5 * surface$albedo * total_horizontal * GLOBE_EMISSIVITY

  total_solar_absorbed <- direct_absorbed + diffuse_absorbed + reflected_absorbed

  # Sky temperature (approximation)
  T_sky <- temp - 20

  # Ground surface temperature from its energy balance
  T_ground <- .ground_surface_temp(temp, total_horizontal, wind_speed, surface)
  T_ground_K <- T_ground + ABS_ZERO
  # Incoming from below: own emission plus reflected sky
  ground_lw_in <- surface$emissivity * STEFAN_BOLTZMANN * T_ground_K^4 +
    (1 - surface$emissivity) * STEFAN_BOLTZMANN * (T_sky + ABS_ZERO)^4

  # Newton's method to solve globe temperature
  T_globe <- temp + 5

  for (iter in 1:50) {
    T_globe_K <- T_globe + ABS_ZERO
    T_air_K <- temp + ABS_ZERO
    T_sky_K <- T_sky + ABS_ZERO

    # Radiative exchange with sky and ground
    rad_sky <- 0.5 * GLOBE_EMISSIVITY * STEFAN_BOLTZMANN * (T_sky_K^4 - T_globe_K^4)
    rad_ground <- 0.5 * GLOBE_EMISSIVITY * STEFAN_BOLTZMANN * (ground_lw_in / STEFAN_BOLTZMANN - T_globe_K^4)

    # Heat balance: solar + rad_exchange + convection = 0
    Q_solar <- total_solar_absorbed
    Q_rad <- rad_sky + rad_ground
    Q_conv <- hc_globe * (temp - T_globe)

    balance <- Q_solar + Q_rad + Q_conv

    # Derivative for Newton's method
    drad_dT <- -4 * GLOBE_EMISSIVITY * STEFAN_BOLTZMANN * T_globe_K^3
    dconv_dT <- -hc_globe
    dbalance_dT <- drad_dT + dconv_dT

    # Newton step
    if (abs(dbalance_dT) > 1e-10) {
      delta <- -balance / dbalance_dT
      delta <- max(-5, min(5, delta))
      T_globe <- T_globe + delta

      if (abs(delta) < 0.01) break
    } else {
      break
    }
  }

  # Sanity check - globe temp should be reasonable
  T_globe <- max(temp - 5, min(temp + 30, T_globe))

  return(T_globe)
}

#' Calculate globe temperature (vectorised)
#'
#' Vectorised wrapper around `solve_globe_temp()` using [purrr::pmap_dbl()].
#'
#' @param temp Air temperature in degrees Celsius.
#' @param wind_speed Wind speed in m/s.
#' @param direct_solar Direct beam solar radiation in W/m^2.
#' @param diffuse_solar Diffuse sky solar radiation in W/m^2.
#' @param zenith Solar zenith angle in degrees.
#' @param albedo Ground albedo (0--1). `NULL` (default) uses the albedo of
#'   `surface`; otherwise it overrides it.
#' @param surface A [ground_surface()] object.
#' @param verbose If `TRUE`, pass observation index to solver for warnings.
#'
#' @return Numeric vector of globe temperatures in degrees Celsius.
#' @keywords internal
calculate_globe_temp <- function(temp, wind_speed, direct_solar, diffuse_solar,
                                 zenith, albedo = NULL, verbose = FALSE,
                                 surface = ground_surface()) {
  n_obs <- length(temp)

  pmap_dbl(
    list(temp, wind_speed, direct_solar, diffuse_solar, zenith, seq_len(n_obs)),
    function(t, ws, ds, df, z, idx) {
      if (is.na(t) || is.na(ws) || is.na(ds) || is.na(df) || is.na(z)) {
        return(NA_real_)
      }
      solve_globe_temp(t, ws, ds, df, z, albedo,
                       index = if (verbose) idx else NULL, surface = surface)
    }
  )
}

#' Direct-normal irradiance from direct radiation on a horizontal plane
#'
#' @param direct_solar Direct radiation on a horizontal plane, W/m^2.
#' @param zenith Solar zenith angle in degrees.
#'
#' @return DNI in W/m^2: `direct_solar / cos(zenith)` with cos(zenith) floored
#'   at cos(85 degrees), capped at the solar constant (1361 W/m^2), and 0 when
#'   the sun is at or below the horizon. `NA` in gives `NA` out.
#' @keywords internal
.direct_normal <- function(direct_solar, zenith) {
  cos_z <- cos(zenith * pi / 180)
  dni <- pmin(direct_solar / pmax(cos_z, cos(85 * pi / 180)), 1361)
  dplyr::if_else(zenith >= 90, 0, dni)
}

#' Ground surface temperature from a surface energy balance
#'
#' Solves `(1 - g) * ((1 - albedo) * S_h + eps * sigma * T_sky^4 -
#' eps * sigma * Ts^4) = h_g * (Ts - T_air)` for `Ts`, with
#' `h_g = 5.7 + 3.8 * wind_speed` and `T_sky = T_air - 20`. The balance is
#' monotonic in `Ts`, so there is one root.
#'
#' @param temp Air temperature, degrees C.
#' @param shortwave Horizontal total (direct + diffuse) shortwave, W/m^2.
#' @param wind_speed Wind speed at body height, m/s.
#' @param surface A [ground_surface()] object.
#'
#' @return Surface temperature in degrees C (`NA` if any input is `NA`).
#' @keywords internal
.ground_surface_temp <- function(temp, shortwave, wind_speed, surface) {
  sigma <- TWL_CONSTANTS$STEFAN_BOLTZMANN
  k <- TWL_CONSTANTS$ABS_ZERO
  with(surface, purrr::pmap_dbl(
    list(temp, shortwave, wind_speed),
    function(t, s_h, ws) {
      if (is.na(t) || is.na(s_h) || is.na(ws)) {
        return(NA_real_)
      }
      h_g <- 5.7 + 3.8 * ws
      t_sky_k <- t - 20 + k
      f <- function(ts) {
        (1 - g_fraction) *
          ((1 - albedo) * s_h + emissivity * sigma * (t_sky_k^4 - (ts + k)^4)) -
          h_g * (ts - t)
      }
      stats::uniroot(f, c(t - 60, t + 120), tol = 1e-10)$root
    }
  ))
}
