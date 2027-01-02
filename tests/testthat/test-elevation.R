# Elevation filter of get_range(), offline with synthetic DEMs

# 15 locations at x 20-24, y 0-2; one ecoregion covering x 10-40, y -10-10;
# DEM: 0 m west of x = 25, 2000 m east of it
elev_case <- function() {
  occ <- expand.grid(decimalLongitude = 20:24, decimalLatitude = 0:2)
  occ$input_search <- "Fakus testus"
  eco <- terra::as.polygons(terra::ext(10, 40, -10, 10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  dem <- terra::rast(terra::ext(0, 50, -20, 20), resolution = 0.5, crs = "EPSG:4326")
  terra::values(dem) <- ifelse(terra::crds(dem)[, 1] < 25, 0, 2000)
  list(occ = occ, eco = eco, dem = dem)
}

test_that("band: quantiles from 20 locations, min-max below, nothing below 3", {
  dem <- terra::rast(terra::ext(0, 100, 0, 1), resolution = 1, crs = "EPSG:4326")
  terra::values(dem) <- 0:99 * 10                     # elevation = 10 x column
  loc <- function(n) cbind(seq_len(n) - 0.5, 0.5)     # columns 0 .. n-1
  b <- gbif.range:::.elev_band(loc(100), dem)
  expect_equal(as.numeric(b), stats::quantile(0:99 * 10, c(0.005, 0.995),
    names = FALSE) + c(-100, 100))
  expect_equal(attr(b, "locations"), 100)
  expect_equal(as.numeric(gbif.range:::.elev_band(loc(19), dem)), c(-100, 280))
  expect_null(gbif.range:::.elev_band(loc(2), dem))
  expect_null(gbif.range:::.elev_band(cbind(c(200, 201, 202), 0.5), dem)) # no elevation
})

test_that("get_range(elevation = <SpatRaster>) clips the range to the band", {
  k <- elev_case()
  r0 <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  expect_message(r1 <- get_range(k$occ, k$eco, "ECO_NAME", elevation = k$dem),
    "Elevation filter: band -100 to 100 m \\(15 locations, min-max")
  e <- r1$diagnostics$elevation
  expect_true(e$applied)
  expect_equal(e$band, c(-100, 100))
  expect_gt(as.vector(terra::ext(r0$rangeOutput))[2], 25)  # unfiltered: reaches the 2000 m side
  expect_lte(as.vector(terra::ext(r1$rangeOutput))[2], 25)
  expect_equal(names(r1$rangeOutput), names(r0$rangeOutput))
  a0 <- sum(terra::expanse(r0$rangeOutput, unit = "km"))
  expect_equal(e$area_removed_km2, a0 - e$area_km2, tolerance = 1e-6)
  expect_null(r0$diagnostics$elevation)
  # stored for refits
  expect_s4_class(r1$init.args$elevation, "SpatRaster")
  # SpatRaster output after filtering
  r2 <- get_range(k$occ, k$eco, "ECO_NAME", elevation = k$dem, format = "SpatRaster",
    verbose = FALSE)
  expect_s4_class(r2$rangeOutput, "SpatRaster")
})

test_that("elevation = TRUE uses read_env('elevation'); a failed download leaves the range", {
  k <- elev_case()
  testthat::local_mocked_bindings(read_env = function(layers, extent, ...) {
    expect_equal(layers, "elevation"); terra::crop(k$dem, extent)
  }, .package = "gbif.range")
  r <- get_range(k$occ, k$eco, "ECO_NAME", elevation = TRUE, verbose = FALSE)
  expect_true(r$diagnostics$elevation$applied)
  expect_true(isTRUE(r$init.args$elevation))
  testthat::local_mocked_bindings(read_env = function(...) NULL, .package = "gbif.range")
  expect_warning(r <- get_range(k$occ, k$eco, "ECO_NAME", elevation = TRUE, verbose = FALSE),
    "Elevation layer not available")
  expect_false(r$diagnostics$elevation$applied)
})

test_that("wrong 'elevation' values stop", {
  k <- elev_case()
  expect_error(get_range(k$occ, k$eco, "ECO_NAME", elevation = "etopo", verbose = FALSE),
    "'elevation' must be NULL")
  p <- terra::project(k$dem, "EPSG:3857")
  expect_error(get_range(k$occ, k$eco, "ECO_NAME", elevation = p, verbose = FALSE),
    "longitude / latitude")
})

test_that("the band uses only the locations kept: not outside, not isolated", {
  k <- elev_case()
  # one more location outside the ecoregion (x = 45), on the 2000 m side
  occ <- rbind(k$occ, data.frame(decimalLongitude = 45, decimalLatitude = 0,
    input_search = "Fakus testus"))
  r <- get_range(occ, k$eco, "ECO_NAME", elevation = k$dem, verbose = FALSE)
  expect_equal(r$diagnostics$outside, 1)
  expect_equal(gbif.range:::.range_adaptive(occ, k$eco, "ECO_NAME")$outside, "45 0")
  expect_equal(r$diagnostics$elevation$locations, 15)
  expect_equal(r$diagnostics$elevation$band, c(-100, 100))
  # an isolated location (x = 39, in the ecoregion, 2000 m side) is left out
  # of the band; with outliers = TRUE it is kept and counts
  occ2 <- rbind(k$occ, data.frame(decimalLongitude = 39, decimalLatitude = 9,
    input_search = "Fakus testus"))
  ra <- gbif.range:::.range_adaptive(occ2, k$eco, "ECO_NAME")
  expect_equal(ra$isolated, "39 9")
  r1 <- get_range(occ2, k$eco, "ECO_NAME", elevation = k$dem, verbose = FALSE)
  expect_equal(r1$diagnostics$elevation$locations, 15)
  expect_equal(r1$diagnostics$elevation$band, c(-100, 100))
  r2 <- get_range(occ2, k$eco, "ECO_NAME", elevation = k$dem, outliers = TRUE,
    verbose = FALSE)
  expect_equal(r2$diagnostics$elevation$locations, 16)
  expect_equal(r2$diagnostics$elevation$band, c(-100, 2100))
})

test_that("a user elevation raster not covering the range warns once", {
  k <- elev_case()
  # DEM over x 15-30 only: the range (x ~10-35) sticks out of it
  part <- terra::crop(k$dem, terra::ext(15, 30, -20, 20))
  w <- character(0)
  r <- withCallingHandlers(get_range(k$occ, k$eco, "ECO_NAME", elevation = part,
    verbose = FALSE), warning = function(x) {
      w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_equal(sum(grepl("covers only part of the range", w)), 1)
  expect_true(r$diagnostics$elevation$applied)
  e <- as.vector(terra::ext(r$rangeOutput))
  expect_gte(e[1], 15 - 1e-6); expect_lte(e[2], 30 + 1e-6)
  # cv_range() refits: not repeated per fold
  w <- character(0)
  withCallingHandlers(suppressMessages(cv_range(r, nfolds = 3, verbose = FALSE)),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("covers only part", w)))
  # the full DEM, also with NA cells inside (land-only layer): no warning
  expect_no_warning(get_range(k$occ, k$eco, "ECO_NAME", elevation = k$dem, verbose = FALSE))
  na <- k$dem; na[terra::cellFromXY(na, cbind(38, 8))] <- NA
  na <- terra::ifel(terra::init(na, "x") > 35, NA, na)
  expect_no_warning(get_range(k$occ, k$eco, "ECO_NAME", elevation = na, verbose = FALSE))
  # a global raster: no warning
  g <- terra::rast(resolution = 1, crs = "EPSG:4326"); terra::values(g) <- 0
  expect_no_warning(get_range(k$occ, k$eco, "ECO_NAME", elevation = g, verbose = FALSE))
  # filter not applied (fewer than 3 locations with an elevation): no warning
  tiny <- terra::crop(k$dem, terra::ext(20, 20.5, 0, 0.5))
  w <- character(0)
  withCallingHandlers(get_range(k$occ, k$eco, "ECO_NAME", elevation = tiny,
    verbose = FALSE), warning = function(x) {
      w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("covers only part", w)))
})

test_that("elevation = TRUE never gives the coverage warning (date line, pole)", {
  occ <- data.frame(decimalLongitude = c(178, 179, 179.5, 178.5, 179.9),
    decimalLatitude = c(85, 86, 87, 88, 89))
  eco <- terra::as.polygons(terra::ext(170, 180, 80, 90), crs = "EPSG:4326")
  eco$ECO_NAME <- "polar"
  dem <- terra::rast(terra::ext(-180, 180, -90, 90), resolution = 0.5, crs = "EPSG:4326")
  terra::values(dem) <- 0
  testthat::local_mocked_bindings(read_env = function(layers, extent, ...) {
    terra::crop(dem, extent) }, .package = "gbif.range")
  r <- expect_no_warning(get_range(occ, eco, "ECO_NAME", elevation = TRUE, verbose = FALSE))
  expect_true(r$diagnostics$elevation$applied)
})

test_that("elevation filter ecoregion by ecoregion: same cut as one mask of the whole range", {
  sq <- function(x0, x1, y0, y1) terra::as.polygons(terra::ext(x0, x1, y0, y1),
    crs = "EPSG:4326")
  range <- rbind(sq(0, 10, 0, 10), sq(10, 20, 0, 10), sq(30, 40, 0, 10))
  range$ECO <- c("a", "b", "c"); range$species <- "x"
  dem <- terra::rast(terra::ext(-5, 45, -5, 15), resolution = 0.5, crs = "EPSG:4326")
  xy <- terra::crds(dem)
  # 'c' lies entirely above the band: dropped
  terra::values(dem) <- ifelse(xy[, 1] > 30, 5000, (xy[, 1] + xy[, 2]) * 50)
  loc <- cbind(c(2, 5, 8, 12, 15), c(2, 5, 8, 3, 6))
  b <- gbif.range:::.elev_band(loc, dem)
  # the cut as one mask of the whole range (the earlier code)
  d <- terra::mask(terra::crop(dem, range, snap = "out"), range, touches = TRUE)
  p <- terra::as.polygons(terra::ifel(d >= b[1] & d <= b[2], 1, NA), dissolve = TRUE)
  ref <- terra::intersect(range, p)[, names(range)]
  ef <- suppressMessages(gbif.range:::.elev_filter(range, loc, dem, verbose = TRUE))
  expect_identical(ef$range$ECO, ref$ECO)
  expect_equal(terra::expanse(ef$range), terra::expanse(ref), tolerance = 1e-10)
  expect_true(ef$info$applied)
})
