# Tests for ground_surface(), .ground_surface_temp() and the `surface`
# argument of generate_twl() (spec: meteoHazard globe temperature, section 2).

SIGMA <- 5.67e-8

# Residual of the surface energy balance (W/m2) for a returned Ts in deg C.
ground_residual <- function(Ts, temp, S_h, wind, surface) {
  Tk <- Ts + 273.15
  Tsky <- temp - 20 + 273.15
  hg <- 5.7 + 3.8 * wind
  (1 - surface$g_fraction) *
    ((1 - surface$albedo) * S_h +
       surface$emissivity * SIGMA * Tsky^4 -
       surface$emissivity * SIGMA * Tk^4) -
    hg * (Ts - temp)
}

# ---------------------------------------------------------------------------
# ground_surface()
# ---------------------------------------------------------------------------
test_that("ground_surface defaults to asphalt with the tabulated properties", {
  s <- ground_surface()
  expect_s3_class(s, "meteoHazard_ground_surface")
  expect_equal(s$albedo, 0.12)
  expect_equal(s$emissivity, 0.95)
  expect_equal(s$g_fraction, 0.35)
})

test_that("ground_surface('bare_soil') has the tabulated properties", {
  s <- ground_surface("bare_soil")
  expect_s3_class(s, "meteoHazard_ground_surface")
  expect_equal(s$albedo, 0.25)
  expect_equal(s$emissivity, 0.92)
  expect_equal(s$g_fraction, 0.30)
})

test_that("ground_surface arguments override the type's values", {
  s <- ground_surface("bare_soil", albedo = 0.4)
  expect_equal(s$albedo, 0.4)
  expect_equal(s$emissivity, 0.92)
  expect_equal(s$g_fraction, 0.30)
  s2 <- ground_surface("asphalt", emissivity = 0.8, g_fraction = 0.1)
  expect_equal(s2$albedo, 0.12)
  expect_equal(s2$emissivity, 0.8)
  expect_equal(s2$g_fraction, 0.1)
})

test_that("ground_surface validates its inputs", {
  expect_error(ground_surface(albedo = -0.01), class = "meteoHazard_input_error")
  expect_error(ground_surface(albedo = 1), class = "meteoHazard_input_error")
  expect_error(ground_surface(g_fraction = 1), class = "meteoHazard_input_error")
  expect_error(ground_surface(g_fraction = -0.1), class = "meteoHazard_input_error")
  expect_error(ground_surface(emissivity = 0), class = "meteoHazard_input_error")
  expect_error(ground_surface(emissivity = 1.01), class = "meteoHazard_input_error")
  expect_error(ground_surface(albedo = NA_real_), class = "meteoHazard_input_error")
  expect_error(ground_surface(albedo = c(0.1, 0.2)), class = "meteoHazard_input_error")
  expect_error(ground_surface(emissivity = "high"), class = "meteoHazard_input_error")
  # Unknown type: spec says only "errors" (class not stated)
  expect_error(ground_surface("granite"))
})

test_that("ground_surface accepts the boundary values", {
  expect_no_error(ground_surface(albedo = 0, g_fraction = 0, emissivity = 1))
  expect_no_error(ground_surface(albedo = 0.999, g_fraction = 0.999, emissivity = 0.001))
})

# ---------------------------------------------------------------------------
# .ground_surface_temp()
# ---------------------------------------------------------------------------
test_that("returned Ts satisfies the surface energy balance", {
  for (type in c("asphalt", "bare_soil")) {
    s <- ground_surface(type)
    for (S_h in c(0, 300, 900)) {
      for (w in c(0.2, 2, 6)) {
        Ts <- .ground_surface_temp(37, S_h, w, s)
        expect_lt(abs(ground_residual(Ts, 37, S_h, w, s)), 0.01,
                  label = sprintf("%s S_h=%g wind=%g", type, S_h, w))
      }
    }
  }
})

test_that("midday asphalt and bare soil are hot but plausible", {
  Ts_a <- .ground_surface_temp(37, 900, 2, ground_surface("asphalt"))
  Ts_b <- .ground_surface_temp(37, 900, 2, ground_surface("bare_soil"))
  expect_gt(Ts_a, 50); expect_lt(Ts_a, 70)
  expect_gt(Ts_b, 45); expect_lt(Ts_b, 70)
})

test_that("Ts rises with shortwave and falls with wind", {
  s <- ground_surface("asphalt")
  Ts_sw <- purrr::map_dbl(c(0, 200, 500, 900), \(x) .ground_surface_temp(37, x, 2, s))
  expect_true(all(diff(Ts_sw) > 0))
  Ts_w <- purrr::map_dbl(c(0.5, 2, 5), \(w) .ground_surface_temp(37, 900, w, s))
  expect_true(all(diff(Ts_w) < 0))
})

test_that("at night (S_h = 0) the surface is cooler than the air", {
  for (type in c("asphalt", "bare_soil")) {
    expect_lt(.ground_surface_temp(37, 0, 2, ground_surface(type)), 37)
  }
})

test_that("lower albedo gives a hotter surface", {
  dark <- .ground_surface_temp(37, 900, 2, ground_surface("asphalt", albedo = 0.05))
  light <- .ground_surface_temp(37, 900, 2, ground_surface("asphalt", albedo = 0.40))
  expect_gt(dark, light)
})

test_that(".ground_surface_temp is vectorised and propagates NA", {
  s <- ground_surface("asphalt")
  out <- .ground_surface_temp(c(37, 37, NA, 37, 37), c(900, 0, 900, NA, 900),
                              c(2, 2, 2, 2, NA), s)
  expect_length(out, 5L)
  expect_true(out[1] > out[2])
  expect_true(all(is.na(out[3:5])))
  expect_equal(out[1], .ground_surface_temp(37, 900, 2, s), tolerance = 1e-9)
})

# ---------------------------------------------------------------------------
# generate_twl(): surface argument and end-to-end behaviour
# ---------------------------------------------------------------------------
# 2026-12-03 17:00 Sydney (AEDT) at lat -33.73, lon 150.61: zenith ~54 deg.
# generate_twl() returns a units object; drop units for numeric comparisons.
afternoon_twl <- function(direct = 600, diffuse = 130, ...) {
  units::drop_units(generate_twl(
    datetime = as.POSIXct("2026-12-03 17:00:00", tz = "Australia/Sydney"),
    latitude = -33.73, longitude = 150.61,
    temp = 37, RH = 20, wind_speed = 3.6, wind_height = 10,
    direct_solar = direct, diffuse_solar = diffuse, pressure = 987,
    verbose = FALSE, ...
  ))
}

test_that("the end-to-end scenario has the intended zenith (50-62 degrees)", {
  z <- calculate_solar_position(
    as.POSIXct("2026-12-03 17:00:00", tz = "Australia/Sydney"), -33.73, 150.61
  )$zenith
  # The package gives ~56.2 deg at exactly 17:00 (~54 was a mid-hour estimate).
  expect_gte(z, 50)
  expect_lte(z, 62)
})

test_that("generate_twl accepts surface names and ground_surface objects", {
  expect_equal(afternoon_twl(surface = "bare_soil"),
               afternoon_twl(surface = ground_surface("bare_soil")),
               tolerance = 1e-9)
  expect_equal(afternoon_twl(),  # default is asphalt
               afternoon_twl(surface = "asphalt"), tolerance = 1e-9)
})

test_that("bare_soil and asphalt give different afternoon TWL", {
  expect_gt(abs(afternoon_twl(surface = "bare_soil") -
                  afternoon_twl(surface = "asphalt")), 1e-6)
})

test_that("afternoon TWL is below the no-sun TWL for both surfaces", {
  # Direct beam at ~54 deg zenith is 600/cos(54) ~ 1020 W/m2 normal, i.e. ~240
  # W/m2 absorbed by the globe, plus a hot surface: strictly less TWL than
  # with no radiation at all.
  for (sf in c("asphalt", "bare_soil")) {
    expect_lt(afternoon_twl(surface = sf),
              afternoon_twl(direct = 0, diffuse = 0, surface = sf))
  }
})

test_that("more direct beam lowers afternoon TWL (beam no longer undercounted)", {
  expect_lt(afternoon_twl(direct = 600), afternoon_twl(direct = 300))
})

test_that("albedo = still overrides the surface albedo", {
  expect_equal(afternoon_twl(albedo = 0.25, surface = "asphalt"),
               afternoon_twl(surface = ground_surface("asphalt", albedo = 0.25)),
               tolerance = 1e-9)
  expect_equal(afternoon_twl(albedo = 0.12, surface = "bare_soil"),
               afternoon_twl(surface = ground_surface("bare_soil", albedo = 0.12)),
               tolerance = 1e-9)
  expect_gt(abs(afternoon_twl(albedo = 0.12, surface = "bare_soil") -
                  afternoon_twl(surface = "bare_soil")), 1e-6)
})

test_that("invalid surface gives a meteoHazard_input_error", {
  expect_error(afternoon_twl(surface = "granite"), class = "meteoHazard_input_error")
  expect_error(afternoon_twl(surface = 42), class = "meteoHazard_input_error")
  expect_error(afternoon_twl(surface = c("asphalt", "bare_soil")),
               class = "meteoHazard_input_error")
})

test_that("with no sun at all TWL stays finite and within [60, 380]", {
  for (sf in c("asphalt", "bare_soil")) {
    v <- afternoon_twl(direct = 0, diffuse = 0, surface = sf)
    expect_true(is.finite(v))
    expect_gte(v, 60)
    expect_lte(v, 380)
  }
})
