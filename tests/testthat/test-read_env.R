# Offline: read_env() reads from a local folder posing as the release
# (options(gbif.range.env_url = "file://...")); make_ecoreg(standardize)

fake_release <- function(dir, layers) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (l in layers) {
    r <- terra::rast(terra::ext(110, 160, -45, -5), resolution = 1, crs = "EPSG:4326")
    terra::values(r) <- seq_len(terra::ncell(r))
    terra::writeRaster(r, file.path(dir, env_list[[l]]$file), datatype = "INT4S",
      overwrite = TRUE)
  }
  paste0("file://", normalizePath(dir), "/")
}

test_that("env_list describes 9 layers in 5 groups", {
  expect_length(env_list, 9)
  expect_true(all(vapply(env_list, function(x) all(c("file", "group", "description",
    "unit", "scale", "source") %in% names(x)), logical(1))))
  expect_setequal(unique(vapply(env_list, `[[`, "", "group")),
    c("climate", "soil", "vegetation", "human", "elevation"))
})

test_that("read_env(): groups, download once, crop, real units", {
  rel <- fake_release(withr::local_tempdir(), c("bio1", "bio12", "bio4", "bio15"))
  withr::local_options(gbif.range.env_url = rel)
  d <- withr::local_tempdir()
  expect_message(r <- read_env("climate", extent = c(120, 130, -30, -20), save_dir = d),
    "Downloading bio1")
  expect_equal(names(r), c("bio1", "bio12", "bio4", "bio15"))
  expect_equal(as.vector(terra::ext(r)), c(xmin = 120, xmax = 130, ymin = -30, ymax = -20))
  raw <- read_env("climate", real_units = FALSE, save_dir = d)
  expect_equal(terra::values(read_env("bio1", save_dir = d))[1:3],
    terra::values(raw$bio1)[1:3] * 0.1)
  # second call: no download
  expect_no_message(read_env("bio1", save_dir = d))
  # extent from a spatial object
  v <- terra::vect(terra::ext(140, 150, -40, -35), crs = "EPSG:4326")
  expect_equal(as.vector(terra::ext(read_env("bio12", extent = v, save_dir = d))),
    c(xmin = 140, xmax = 150, ymin = -40, ymax = -35))
})

test_that("read_env(): wrong requests stop, unreachable source gives NULL", {
  d <- withr::local_tempdir()
  expect_error(read_env("rain", save_dir = d), "Unknown layer or group: rain")
  expect_error(read_env(c("bio1", "elevation"), save_dir = d), "request it alone")
  withr::local_options(gbif.range.env_url = "file:///nonexistent-gbifrange-release/")
  expect_message(r <- read_env("hfp", save_dir = d), "Could not download 'hfp'")
  expect_null(r)
  expect_false(any(grepl("\\.part$", list.files(d))))
})

test_that("make_ecoreg(): layers are standardized by default", {
  # two gradients: 'small' in units, 'large' 1000 times larger
  r <- terra::rast(nrows = 40, ncols = 40, xmin = 0, xmax = 40, ymin = 0, ymax = 40,
    crs = "EPSG:4326", nlyrs = 2)
  xy <- terra::crds(r)
  terra::values(r) <- cbind(small = xy[, 1], large = xy[, 2] * 1000)
  names(r) <- c("small", "large")
  r2 <- function(k, x) summary(stats::lm(x ~ factor(k)))$r.squared
  v <- terra::values(r)
  set.seed(1); a <- terra::values(make_ecoreg(r, 9, format = "SpatRaster",
    verbose = FALSE, standardize = FALSE))[, 1]
  set.seed(1); b <- terra::values(make_ecoreg(r, 9, format = "SpatRaster",
    verbose = FALSE))[, 1]
  # raw values: the large layer dominates the classes
  expect_lt(r2(a, v[, "small"]), 0.3)
  expect_gt(r2(a, v[, "large"]), 0.95)
  # standardized: both layers shape the classes
  expect_gt(r2(b, v[, "small"]), 0.7)
  expect_gt(r2(b, v[, "large"]), 0.7)
})

test_that("read_env() checks 'extent' and 'real_units' before any download", {
  testthat::local_mocked_bindings(
    download.file = function(...) stop("download attempted"), .package = "utils")
  sd <- file.path(tempdir(), "env_checks"); dir.create(sd, showWarnings = FALSE)
  msg <- "'extent' must be c\\(xmin, xmax, ymin, ymax\\) in degrees or a spatial object"
  for (x in list(c(2, 1, 0, 1), c(0, 1, 1, 1), c(0, 1), c(NA, 1, 0, 1), "europe",
    c(200, 210, 0, 1), list(1, 2))) {
    expect_error(read_env("bio1", extent = x, save_dir = sd), msg)
  }
  expect_error(read_env("bio1", real_units = "yes", save_dir = sd), "real_units")
})

test_that("read_env() extent: projected objects are converted to lon/lat", {
  f <- gbif.range:::.env_extent
  v <- terra::vect("POLYGON ((0 0, 1e5 0, 1e5 1e5, 0 1e5, 0 0))", crs = "EPSG:3857")
  ll <- as.vector(f(v))
  expect_equal(unname(ll[c(1, 3)]), c(0, 0)); expect_lt(ll[2], 1); expect_gt(ll[2], 0.8)
  expect_equal(as.vector(f(sf::st_as_sf(v))), ll)
  expect_equal(as.vector(f(sf::st_bbox(sf::st_as_sf(v)))), ll)
  expect_equal(as.vector(f(terra::rast(v, ncols = 2, nrows = 2))), ll)
  # lon/lat inputs and plain extents are unchanged
  expect_equal(as.vector(f(c(1, 2, 3, 4))), c(xmin = 1, xmax = 2, ymin = 3, ymax = 4))
  expect_equal(as.vector(f(terra::ext(1, 2, 3, 4))), c(xmin = 1, xmax = 2, ymin = 3, ymax = 4))
  ll2 <- terra::project(v, "EPSG:4326")
  expect_equal(as.vector(f(ll2)), as.vector(terra::ext(ll2)))
})

test_that("read_env() download message: size and tempdir() note", {
  testthat::local_mocked_bindings(
    download.file = function(url, destfile, ...) stop("offline"), .package = "utils")
  m <- testthat::capture_messages(read_env("bio1", save_dir = tempdir()))
  expect_true(any(grepl("kept for this R session only", m)))
  expect_true(any(grepl("Downloading bio1 \\(Mean annual temperature, 3 to 11 MB\\)", m)))
  m2 <- testthat::capture_messages(read_env("elevation", save_dir = tempdir()))
  expect_true(any(grepl("~210 MB", m2)))
  sd <- file.path(tempdir(), "env_keep"); dir.create(sd, showWarnings = FALSE)
  m3 <- testthat::capture_messages(read_env("bio1", save_dir = sd))
  expect_false(any(grepl("R session only", m3)))
})
