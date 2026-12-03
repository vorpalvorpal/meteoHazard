# Tests for .globe_convection_coef() and .mean_radiant_temp(), and the
# end-to-end effect on generate_twl().
#
# MRT is the inversion of the globe's own heat balance, using the same
# convective coefficient as solve_globe_temp():
#   Tmrt^4 = Tg^4 + hc_globe / (eps_g * sigma) * (Tg - Ta)   (kelvin)

# ---------------------------------------------------------------------------
# 1. .globe_convection_coef()
# ---------------------------------------------------------------------------

test_that(".globe_convection_coef() matches the Nu correlation by hand at 1.33 m/s", {
  # D = 0.15 m, nu = 1.5e-5 m2/s, k = 0.028 W/mK, Pr = 0.71
  # Re  = 1.33 * 0.15 / 1.5e-5            = 13300
  # sqrt(Re)                              = 115.3256
  # Pr^0.33 = exp(0.33 * ln 0.71)
  #         = exp(0.33 * -0.342490)       = 0.893131
  # Nu  = 2 + 0.6 * 115.3256 * 0.893131   = 63.8005
  # hc  = Nu * 0.028 / 0.15 = 63.8005 * 0.186667 = 11.9094 W/m2K
  expect_equal(.globe_convection_coef(1.33), 11.9094, tolerance = 1e-5)
})

test_that(".globe_convection_coef() matches the correlation at 4 m/s", {
  # Re = 4 * 0.15 / 1.5e-5 = 40000; sqrt = 200
  # Nu = 2 + 0.6 * 200 * 0.893131 = 109.1757
  # hc = 109.1757 * 0.028 / 0.15 = 20.3795
  expect_equal(.globe_convection_coef(4), 20.3795, tolerance = 1e-5)
})

test_that(".globe_convection_coef() floors wind at 0.2 m/s", {
  # Re = 0.2 * 0.15 / 1.5e-5 = 2000; sqrt = 44.72136
  # Nu = 2 + 0.6 * 44.72136 * 0.893131 = 25.9597
  # hc = 25.9597 * 0.028 / 0.15 = 4.8468
  expect_equal(.globe_convection_coef(0.2), 4.8468, tolerance = 1e-4)
  expect_equal(.globe_convection_coef(0), .globe_convection_coef(0.2))
  expect_equal(.globe_convection_coef(0.05), .globe_convection_coef(0.2))
})

test_that(".globe_convection_coef() rises with wind", {
  hc <- .globe_convection_coef(c(0.2, 0.5, 1, 2, 4))
  expect_true(all(diff(hc) > 0))
})

# ---------------------------------------------------------------------------
# 2. .mean_radiant_temp()
# ---------------------------------------------------------------------------

test_that(".mean_radiant_temp() matches the formula by hand (Tg 55, Ta 38, 1.33 m/s)", {
  # hc = 11.9094 (see above); eps_g * sigma = 0.95 * 5.67e-8 = 5.3865e-8
  # Tg_K = 328.15; Tg_K^4 = 1.159550e10
  # hc / (eps sigma) = 11.9094 / 5.3865e-8 = 2.21096e8
  # * (Tg - Ta = 17)                         = 3.75863e9
  # Tmrt_K^4 = 1.159550e10 + 3.75863e9       = 1.535413e10
  # Tmrt_K   = 1.535413e10^0.25              = 352.011
  # Tmrt     = 78.86 C
  expect_equal(.mean_radiant_temp(55, 38, 1.33), 78.86, tolerance = 1e-4)
})

test_that(".mean_radiant_temp() equals Tg when Tg equals Ta", {
  expect_equal(.mean_radiant_temp(35, 35, 1.33), 35, tolerance = 1e-9)
  expect_equal(.mean_radiant_temp(c(20, 40), c(20, 40), c(0.5, 3)), c(20, 40),
               tolerance = 1e-9)
})

test_that(".mean_radiant_temp() is above Tg when Tg > Ta", {
  expect_gt(.mean_radiant_temp(55, 38, 1.33), 55)
  expect_gt(.mean_radiant_temp(32, 30, 0.5), 32)
})

test_that(".mean_radiant_temp() is below Tg when Tg < Ta", {
  # Not stated in the spec explicitly, but follows from the formula's sign.
  expect_lt(.mean_radiant_temp(28, 30, 1), 28)
})

test_that(".mean_radiant_temp() is vectorised and propagates NA", {
  out <- .mean_radiant_temp(c(55, NA, 55, 55), c(38, 38, NA, 38),
                            c(1.33, 1.33, 1.33, NA))
  expect_length(out, 4)
  expect_equal(out[1], 78.86, tolerance = 1e-4)
  expect_true(all(is.na(out[2:4])))
})

test_that(".mean_radiant_temp() uses the same wind flooring as the globe solve", {
  expect_equal(.mean_radiant_temp(45, 38, 0), .mean_radiant_temp(45, 38, 0.2))
})

# ---------------------------------------------------------------------------
# 3. Consistency with the globe heat balance
# ---------------------------------------------------------------------------

test_that("substituting Tmrt into the globe balance holds", {
  # eps sigma (Tmrt^4 - Tg^4) = hc_globe (Tg - Ta), to 1e-6 relative.
  sigma <- 5.67e-8
  eps <- 0.95
  tg <- solve_globe_temp(38, 1.33, direct_solar = 700, diffuse_solar = 150,
                         zenith = 20)
  expect_gt(tg, 38) # sunny: globe is warmer than the air
  tmrt <- .mean_radiant_temp(tg, 38, 1.33)
  lhs <- eps * sigma * ((tmrt + 273.15)^4 - (tg + 273.15)^4)
  rhs <- .globe_convection_coef(1.33) * (tg - 38)
  expect_equal(lhs, rhs, tolerance = 1e-6)
})

# ---------------------------------------------------------------------------
# 4. End to end through generate_twl()
# ---------------------------------------------------------------------------

twl_case <- function(temp, wind_speed, RH, direct_solar, diffuse_solar) {
  as.numeric(generate_twl(
    datetime      = as.POSIXct("2024-01-15 04:00:00", tz = "UTC"),
    latitude      = -31.95,
    longitude     = 115.86,
    temp          = temp,
    wind_speed    = wind_speed,
    RH            = RH,
    direct_solar  = direct_solar,
    diffuse_solar = diffuse_solar,
    pressure      = 1013,
    verbose       = FALSE
  ))
}

test_that("a sunny 38 C case gives a higher TWL than with the ISO 7726 conversion", {
  # Before the change (ISO 7726 forced-convection MRT, from the 0.5.0 code),
  # 38 C, 1.33 m/s, RH 30, direct 700, diffuse 150 W/m2, Perth 12:00 local
  # gave TWL = 108.44 W/m2. The corrected MRT is lower, so TWL rises (the
  # spec puts the shift at about 15 W/m2; we require at least 5).
  twl_before <- 108.4409
  expect_gt(twl_case(38, 1.33, 30, 700, 150), twl_before + 5)
})

test_that("with no sun TWL changes far less than in sun", {
  # Before the change: 0 solar, 38 C, 1.33 m/s, RH 30 gave 257.1057 W/m2;
  # 0 solar, 30 C, 0.5 m/s, RH 40 gave 283.4039 W/m2.
  # With no sun the globe is not at air temperature (the sky is modelled
  # 20 C colder), so the corrected conversion moves TWL a little here too
  # (about 5 and 3 W/m2), against about 20 W/m2 in the sunny case above.
  expect_lt(abs(twl_case(38, 1.33, 30, 0, 0) - 257.1057), 8)
  expect_lt(abs(twl_case(30, 0.5, 40, 0, 0) - 283.4039), 8)
})
