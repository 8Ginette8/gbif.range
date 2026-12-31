test_that("obs_filter keeps at most one record per species and grid cell", {
  occ <- make_test_gbif()
  # A coarse grid makes it easy to verify the one-record-per-cell behavior.
  grid <- terra::rast(
    xmin = min(occ$decimalLongitude) - 1,
    xmax = max(occ$decimalLongitude) + 1,
    ymin = min(occ$decimalLatitude) - 1,
    ymax = max(occ$decimalLatitude) + 1,
    resolution = 10,
    crs = "EPSG:4326"
  )

  filtered <- obs_filter(occ, grid)
  cell_id <- terra::cellFromXY(grid, as.matrix(filtered[, c("x", "y")]))

  # The output should retain both species while collapsing duplicate cell hits.
  expect_true(all(c("Species", "x", "y") %in% names(filtered)))
  expect_setequal(unique(filtered$Species), unique(occ$input_search))
  expect_equal(anyDuplicated(paste(filtered$Species, cell_id)), 0L)
})

test_that("obs_filter threshold removes sparsely occupied cells", {
  occ_raw <- load_occ_fixture()[1:4, , drop = FALSE]
  # Place three records in one cell and one record in another cell.
  occ_raw$decimalLongitude <- c(10.1, 10.2, 10.3, 30.1)
  occ_raw$decimalLatitude <- c(-5.1, -5.2, -5.3, 5.1)
  occ_raw$input_search <- "Crocuta crocuta"
  occ <- getGBIF(occ_raw)

  grid <- terra::rast(
    xmin = 0,
    xmax = 40,
    ymin = -10,
    ymax = 10,
    resolution = 10,
    crs = "EPSG:4326"
  )

  filtered_all <- obs_filter(occ, grid)
  filtered_threshold <- obs_filter(occ, grid, threshold = 2)

  # Without a threshold both occupied cells remain; with threshold = 2 only
  # the cell containing three records is retained.
  expect_equal(nrow(filtered_all), 2)
  expect_equal(nrow(filtered_threshold), 1)
  expect_equal(filtered_threshold$Species, "Crocuta crocuta")
})

test_that("obs_filter threshold counts records from 'n' for grid outputs", {
  # get_gbif(method = "grid") gives one row per ~10 km cell with the record
  # count in 'n': two rows in one coarse cell (1 + 1 records) and one row
  # holding 5 records in another
  occ <- getGBIF(data.frame(
    input_search = "Fakus testus",
    decimalLongitude = c(10.1, 10.2, 30.1),
    decimalLatitude = c(-5.1, -5.2, 5.1),
    n = c(1, 1, 5)
  ))
  grid <- terra::rast(xmin = 0, xmax = 40, ymin = -10, ymax = 10,
    resolution = 10, crs = "EPSG:4326")

  expect_equal(nrow(obs_filter(occ, grid, threshold = 2)), 2)
  kept <- obs_filter(occ, grid, threshold = 3)
  expect_equal(nrow(kept), 1)
  expect_equal(kept$x, 35)
})

test_that("obs_filter drops records outside 'grid' instead of giving NaN rows (#29)", {
  df <- data.frame(
    input_search = c(rep("Fakus testus", 4), rep("Fakus outsidus", 2)),
    decimalLongitude = c(10.1, 10.2, 30.1, 80, 90, 95),
    decimalLatitude = c(-5.1, -5.2, 5.1, 50, 60, 65)
  )
  occ <- getGBIF(df)
  # The grid covers only part of the records (lon 0-40, lat -10 to 10)
  grid <- terra::rast(xmin = 0, xmax = 40, ymin = -10, ymax = 10,
    resolution = 10, crs = "EPSG:4326")
  expect_message(out <- obs_filter(occ, grid), "3 record\\(s\\) outside 'grid'")
  expect_false(anyNA(out$x) || anyNA(out$y))
  expect_equal(nrow(out), 2)
  expect_equal(unique(out$Species), "Fakus testus")
  expect_message(out2 <- obs_filter(occ, grid, threshold = 2), "outside 'grid'")
  expect_equal(nrow(out2), 1)
  # No message when every record is inside the grid
  expect_no_message(obs_filter(getGBIF(df[1:3, ]), grid))
})
