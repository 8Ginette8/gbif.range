# make_blocks() and make_tiles(), offline

test_that("make_blocks(): clear errors and a quiet grid search", {
  set.seed(1)
  df <- data.frame(x = runif(30), y = runif(30))
  expect_error(make_blocks(nfolds = 5, df = df, nblocks = 3),
    "'nblocks' \\(3\\) must be at least 'nfolds' \\(5\\)")
  expect_error(make_blocks(nfolds = 5, df = df, nblocks = 10),
    "10 blocks need at least 40 points, you have 30")
  df <- data.frame(x = runif(200), y = runif(200))
  out <- utils::capture.output(f <- make_blocks(nfolds = 3, df = df, nblocks = 9))
  expect_length(out, 0)                                # printDetail = FALSE
  expect_setequal(unique(f), 1:3)
  # random folds: unchanged
  expect_length(make_blocks(nfolds = 5, npoints = 23), 23)
})

test_that("make_tiles(): square number of tiles, projected geo in degrees", {
  t20 <- make_tiles(terra::ext(0, 10, 0, 10), ntiles = 20, sext = TRUE)
  expect_length(t20[[1]], 16)
  expect_error(make_tiles(terra::ext(0, 10, 0, 10), ntiles = 0.5), "'ntiles' must be 1 or more")
  v <- terra::vect("POLYGON ((0 0, 1e6 0, 1e6 1e6, 0 1e6, 0 0))", crs = "EPSG:3857")
  tp <- make_tiles(v, ntiles = 4, sext = TRUE)
  e <- tp[[2]][[1]]
  expect_lte(as.vector(e)[2], 10)                      # degrees, not metres
  expect_equal(make_tiles(terra::project(v, "EPSG:4326"), 4, TRUE)[[1]], tp[[1]])
})
