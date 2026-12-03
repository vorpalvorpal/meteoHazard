# Tests for the direct-beam fix in globe temperature (spec: meteoHazard globe
# temperature, section 1).  `direct_solar` is direct radiation on a HORIZONTAL
# plane, so the sphere sees DNI = direct_solar / cos(z), absorbing
# 0.25 * a * DNI with a = 0.95.

# ---------------------------------------------------------------------------
# .direct_normal()
# ---------------------------------------------------------------------------
test_that(".direct_normal divides horizontal direct by cos(zenith)", {
  # cos(60 deg) = 0.5, so 400 / 0.5 = 800
  expect_equal(.direct_normal(400, 60), 800, tolerance = 1e-9)
  # cos(0) = 1
  expect_equal(.direct_normal(650, 0), 650, tolerance = 1e-9)
})

test_that("a fixed DNI is recovered at any zenith below 85 degrees", {
  z <- c(0, 30, 60, 80)
  dni <- 700
  # direct_solar = DNI * cos(z); all well under the 1361 cap
  expect_equal(.direct_normal(dni * cos(z * pi / 180), z), rep(dni, 4),
               tolerance = 1e-9)
})

test_that("direct-beam absorbed at zenith 60, direct 400 is 190 W/m2", {
  # 0.25 * 0.95 * (400 / 0.5) = 0.25 * 0.95 * 800 = 190
  expect_equal(0.25 * 0.95 * .direct_normal(400, 60), 190, tolerance = 1e-9)
})

test_that(".direct_normal floors cos(z) at cos(85 deg)", {
  # cos(85 deg) = 0.0871557; 10 / 0.0871557 = 114.73
  expected <- 10 / cos(85 * pi / 180)
  expect_equal(.direct_normal(10, 85), expected, tolerance = 1e-9)
  expect_equal(.direct_normal(10, 88), expected, tolerance = 1e-9)
  expect_equal(.direct_normal(10, 89.5), expected, tolerance = 1e-9)
})

test_that(".direct_normal is capped at the solar constant 1361", {
  # 1000 / cos(80 deg) = 1000 / 0.17365 = 5758 -> 1361
  expect_equal(.direct_normal(1000, 80), 1361)
  expect_equal(.direct_normal(500, 87), 1361)  # floor gives 500/0.08716 = 5737
})

test_that(".direct_normal is 0 at or below the horizon", {
  expect_equal(.direct_normal(0, 100), 0)
  expect_equal(.direct_normal(50, 100), 0)
  expect_equal(.direct_normal(50, 120), 0)
  # Exactly 90 deg: cos z <= 0 in the spec's sense (the sun is at the horizon).
  # Floating-point cos(pi/2) is +6e-17, so an implementation must not rely on
  # a bare `cos(z) <= 0` test alone.
  expect_equal(.direct_normal(50, 90), 0)
})

test_that(".direct_normal propagates NA and is vectorised", {
  expect_true(is.na(.direct_normal(NA_real_, 30)))
  expect_true(is.na(.direct_normal(300, NA_real_)))
  out <- .direct_normal(c(400, NA, 50, 400), c(60, 30, 100, NA))
  expect_length(out, 4L)
  expect_equal(out[1], 800, tolerance = 1e-9)
  expect_true(is.na(out[2]))
  expect_equal(out[3], 0)
  expect_true(is.na(out[4]))
})

# ---------------------------------------------------------------------------
# solve_globe_temp(): direct beam behaviour
# ---------------------------------------------------------------------------
test_that("zenith 60: direct 400 (horizontal) heats the globe like diffuse 400", {
  # Direct term: 0.25 * 0.95 * (400/0.5) = 190 W/m2.
  # Diffuse term for diffuse 400: 0.5 * 0.95 * 400 = 190 W/m2.
  # Horizontal total S_h = 400 in both, so the ground-reflected term and the
  # ground temperature are identical too.  Hence identical globe temperature.
  tg_direct <- solve_globe_temp(35, 1.5, direct_solar = 400, diffuse_solar = 0,
                                zenith = 60)
  tg_diffuse <- solve_globe_temp(35, 1.5, direct_solar = 0, diffuse_solar = 400,
                                 zenith = 60)
  expect_equal(tg_direct, tg_diffuse, tolerance = 0.05)
})

test_that("same horizontal direct heats the globe more at a higher zenith", {
  # Old code (DNI * cos^2 z) said the opposite.  New: direct term
  # 0.25*0.95*d/cos z grows with z for fixed horizontal d.
  tg_0  <- solve_globe_temp(30, 1.0, 400, 100, zenith = 0)
  tg_60 <- solve_globe_temp(30, 1.0, 400, 100, zenith = 60)
  expect_gt(tg_60, tg_0)
  tg_0b  <- solve_globe_temp(30, 1.0, 100, 50, zenith = 0)
  tg_80b <- solve_globe_temp(30, 1.0, 100, 50, zenith = 80)
  expect_gt(tg_80b, tg_0b)
})

test_that("the beam is absorbed as 0.25*a*DNI (cross-section), not as diffuse", {
  # Same horizontal total S_h on both sides, so the ground temperature and the
  # ground-reflected term are identical; only the sky/beam term differs.
  # Beam at zenith z, horizontal direct d: 0.25*0.95*d/cos z.
  # Same d supplied as diffuse: 0.5*0.95*d.
  # Their difference is 0.95*d*(0.25/cos z - 0.5): zero at z = 60, positive
  # for z > 60, negative for z < 60.  Under the old behaviour (DNI*cos z, so
  # 0.25*0.95*d*cos z with DNI = d) the beam would never exceed the diffuse
  # case at z = 60 or beyond, so this ordering would fail.
  tg_beam <- function(z) solve_globe_temp(35, 1.5, 400, 0, zenith = z)
  tg_diff <- function(z) solve_globe_temp(35, 1.5, 0, 400, zenith = z)
  expect_lt(tg_beam(30), tg_diff(30))
  expect_equal(tg_beam(60), tg_diff(60), tolerance = 0.05)
  expect_gt(tg_beam(75), tg_diff(75))
})

test_that("calculate_globe_temp agrees with solve_globe_temp on the new direct term", {
  expect_equal(
    calculate_globe_temp(35, 1.5, 400, 0, 60),
    solve_globe_temp(35, 1.5, 400, 0, 60),
    tolerance = 1e-9
  )
})

test_that("night (zenith > 90, no radiation) still gives a finite globe temperature", {
  tg <- solve_globe_temp(25, 1.0, 0, 0, zenith = 110)
  expect_true(is.finite(tg))
  expect_lt(tg, 25 + 1)
})
