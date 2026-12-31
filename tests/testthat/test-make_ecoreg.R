test_that("make_ecoreg creates offline polygon ecoregions", {
  # Two small rasters are enough to exercise the CLARA-based partitioning code.
  r1 <- terra::rast(
    ncols = 4,
    nrows = 4,
    xmin = 0,
    xmax = 4,
    ymin = 0,
    ymax = 4,
    crs = "EPSG:4326"
  )
  r2 <- r1
  terra::values(r1) <- rep(c(1, 2, 3, 4), each = 4)
  terra::values(r2) <- rep(c(4, 3, 2, 1), times = 4)
  env <- c(r1, r2)

  set.seed(1)
  ecoreg <- make_ecoreg(env = env, nclass = 2)

  # Polygon output should include the fields created by make_ecoreg().
  expect_true(inherits(ecoreg, "SpatVector"))
  expect_true(all(c("CLARA", "EcoRegion") %in% names(ecoreg)))
  expect_gte(nrow(as.data.frame(ecoreg)), 1)
})

two_layers <- function(crs = "EPSG:4326", ext = c(0, 4, 0, 4)) {
  r1 <- terra::rast(ncols = 4, nrows = 4, xmin = ext[1], xmax = ext[2],
    ymin = ext[3], ymax = ext[4], crs = crs)
  r2 <- r1
  terra::values(r1) <- rep(c(1, 2, 3, 4), each = 4)
  terra::values(r2) <- rep(c(4, 3, 2, 1), times = 4)
  names(r1) <- "bio1"; names(r2) <- "bio12"
  c(r1, r2)
}

test_that("make_ecoreg checks its arguments before clustering", {
  env <- two_layers()
  expect_error(make_ecoreg(env, 2, standardize = "yes", verbose = FALSE),
    "standardize")
  expect_error(make_ecoreg(env[[1]], 2, verbose = FALSE), "'env' must include")
  expect_error(make_ecoreg(env, 1, verbose = FALSE), "'nclass' must be equal to 2")
  testthat::local_mocked_bindings(clara = function(...) stop("clustering ran"),
    .package = "cluster")
  expect_error(make_ecoreg(env, 2, path = tempdir(), verbose = FALSE),
    "'name' must be given when 'path' is used")
  expect_error(make_ecoreg(env, 2, path = file.path(tempdir(), "no_such"),
    name = "eco", verbose = FALSE), "Folder given in 'path' does not exist")
})

test_that("make_ecoreg: raster layer named EcoRegion; projected env gives lon/lat polygons", {
  set.seed(1)
  ras <- make_ecoreg(two_layers(), 2, format = "SpatRaster", verbose = FALSE)
  expect_equal(names(ras), "EcoRegion")
  # projected input (metres): polygons in EPSG:4326, raster kept projected
  env_m <- two_layers("EPSG:3857", c(0, 4e5, 0, 4e5))
  set.seed(1)
  v <- make_ecoreg(env_m, 2, verbose = FALSE)
  expect_true(terra::is.lonlat(v))
  expect_lt(as.vector(terra::ext(v))[2], 4)            # degrees, not metres
  set.seed(1)
  s <- make_ecoreg(env_m, 2, format = "sf", verbose = FALSE)
  expect_equal(sf::st_crs(s)$epsg, 4326L)
  set.seed(1)
  rm <- make_ecoreg(env_m, 2, format = "SpatRaster", verbose = FALSE)
  expect_false(terra::is.lonlat(rm))
  # lon/lat input: unchanged CRS
  set.seed(1)
  expect_true(terra::is.lonlat(make_ecoreg(two_layers(), 2, verbose = FALSE)))
})
