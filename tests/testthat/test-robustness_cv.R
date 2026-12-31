# cv_range() jackknife / seed and robustness_range(), offline (real refits
# of the adaptive method on small synthetic layers)

grid_case <- function(nx = 6, ny = 5) {
  occ <- expand.grid(decimalLongitude = seq(20, by = 0.7, length.out = nx),
    decimalLatitude = seq(0, by = 0.7, length.out = ny))
  occ$input_search <- "Fakus testus"
  eco <- rbind(terra::as.polygons(terra::ext(10, 23, -10, 10), crs = "EPSG:4326"),
    terra::as.polygons(terra::ext(23, 40, -10, 10), crs = "EPSG:4326"))
  eco$ECO_NAME <- c("west", "east")
  list(occ = occ, eco = eco)
}

test_that("cv_range(): fewer than 25 locations -> jackknife", {
  k <- grid_case(4, 3)                                   # 12 locations
  r <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  expect_message(cv <- cv_range(r, verbose = FALSE), "jackknife instead of 'random-cv'")
  expect_equal(attr(cv, "cv"), "jackknife")
  expect_equal(rownames(cv), c(sprintf("JK%d", 1:12), "Mean"))
  expect_true(all(cv$TP[1:12] + cv$FA[1:12] == 1))
  expect_equal(cv["Mean", "Sensitivity"], mean(cv$TP[1:12]))
  expect_true(all(is.na(cv[1:12, c("TA", "FP", "Specificity", "TSS")])))
})

test_that("jackknife: a location that no rebuilt range reaches is missed", {
  # two locations in different ecoregions, far apart: each rebuilt range
  # covers the other ecoregion only
  occ <- data.frame(decimalLongitude = c(12, 38), decimalLatitude = c(0, 0),
    input_search = "Fakus testus")
  eco <- grid_case()$eco
  r <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  cv <- suppressMessages(cv_range(r, verbose = FALSE))
  expect_equal(cv["Mean", "Sensitivity"], 0)
})

test_that("cv_range(): explicit jackknife, and seeded folds are repeatable", {
  k <- grid_case()                                        # 30 locations
  r <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  jk <- cv_range(r, cv = "jackknife", verbose = FALSE)
  expect_equal(nrow(jk), 31)
  set.seed(99); before <- runif(1); set.seed(99)
  a <- cv_range(r, nfolds = 3, backpoints = 400, seed = 1, verbose = FALSE)
  expect_equal(runif(1), before)                          # global random state restored
  b <- cv_range(r, nfolds = 3, backpoints = 400, seed = 1, verbose = FALSE)
  expect_equal(a, b)
  expect_equal(attr(a, "cv"), "random-cv")
})

test_that("robustness_range(): index, frequency map, repeatable with a seed", {
  k <- grid_case()
  r <- get_range(k$occ, k$eco, "ECO_NAME", strategy = "strict", verbose = FALSE)
  rb <- robustness_range(r, seed = 1, verbose = FALSE)
  expect_gt(rb$index, 0); expect_lte(rb$index, 1)
  expect_s4_class(rb$frequency, "SpatRaster")
  fr <- terra::values(rb$frequency); fr <- fr[!is.na(fr)]
  expect_true(all(fr >= 1 & fr <= 5))
  expect_equal(rb$nfolds, 5); expect_equal(rb$locations, 30); expect_equal(rb$failed, 0)
  expect_equal(robustness_range(r, seed = 1, verbose = FALSE)$index, rb$index)
  # index = area in all maps / area in at least one
  a <- terra::cellSize(rb$frequency, unit = "km")
  all5 <- terra::global(terra::ifel(rb$frequency == 5, a, NA), "sum", na.rm = TRUE)[1, 1]
  any1 <- terra::global(terra::ifel(rb$frequency >= 1, a, NA), "sum", na.rm = TRUE)[1, 1]
  expect_equal(rb$index, all5 / any1)
})

test_that("robustness_range(): identical rebuilt maps give 1; input checks", {
  # dense records in one small ecoregion: every rebuilt map is the whole ecoregion
  occ <- expand.grid(decimalLongitude = seq(20.1, 20.85, by = 0.25),
    decimalLatitude = seq(0.1, 0.85, by = 0.25))            # 16 locations
  eco <- terra::as.polygons(terra::ext(20, 21, 0, 1), crs = "EPSG:4326")
  eco$ECO_NAME <- "small"
  r <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  expect_message(rb <- robustness_range(r, seed = 2, verbose = FALSE), "jackknife")
  expect_equal(rb$index, 1)
  expect_error(robustness_range(r, cv = "block-cv", verbose = FALSE), "Too few unique locations")
  expect_error(robustness_range(r, nfolds = 30, verbose = FALSE), "Fewer unique locations")
  expect_error(robustness_range(r, cv = "loo"), "'random-cv' or 'block-cv'")
})

test_that("spatial blocks hold at least 4 locations each (cv and robustness)", {
  nb <- gbif.range:::.n_blocks
  expect_equal(expect_silent(nb(5, 6, 120)), 30)
  expect_message(k <- nb(5, 6, 60), "60 unique locations: 15 spatial blocks instead of 30")
  expect_equal(k, 15)
  expect_equal(suppressMessages(nb(5, 6, 28)), 7)
  expect_error(nb(5, 6, 19), "at least 20 needed, 4 per block")
  # 30 locations: block-cv used to stop in cluster::clara() (30 blocks)
  k <- grid_case()
  r <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  expect_message(cv <- cv_range(r, cv = "block-cv", backpoints = 400, seed = 1,
    verbose = FALSE), "7 spatial blocks instead of 30")
  expect_equal(nrow(cv), 6)
  expect_message(rb <- robustness_range(r, cv = "block-cv", seed = 1, verbose = FALSE),
    "7 spatial blocks instead of 30")
  expect_true(rb$index > 0 && rb$index <= 1)
})

test_that("nfolds must be a whole number of 2 or more (not for the jackknife)", {
  k <- grid_case()
  r <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  for (nf in list(1, 2.5, -3)) {
    expect_error(cv_range(r, nfolds = nf, verbose = FALSE), "whole number of 2 or more")
    expect_error(robustness_range(r, nfolds = nf, verbose = FALSE), "whole number of 2 or more")
  }
  expect_no_error(cv_range(r, cv = "jackknife", nfolds = 1, verbose = FALSE))
})

test_that("refits without the ecoregion layer or elevation raster stop clearly", {
  k <- grid_case()
  r <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  r$init.args$ecoreg <- NULL
  expect_error(cv_range(r, verbose = FALSE), "read_range_rds\\(file, ecoreg = \\.\\.\\.\\)")
  expect_error(robustness_range(r, verbose = FALSE), "ecoregion layer is missing")
  r2 <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  r2$diagnostics$elevation <- list(applied = TRUE)   # built with a DEM, DEM left out
  expect_error(cv_range(r2, verbose = FALSE), "read_range_rds\\(file, elevation = \\.\\.\\.\\)")
})

test_that("optme(): same value as the 1.9.2 version (stats::aggregate)", {
  old <- function(x, nms, grps, tot) {
    grp <- vapply(grps, sum, FUN.VALUE = numeric(1))
    x <- as.numeric(as.character(x))
    agg.vals <- stats::aggregate(nms, by = list(x), FUN = "sum")
    for (i in seq_along(grp)) {
      if (i %in% agg.vals$Group.1) grp[i] <- agg.vals$x[which(agg.vals$Group.1 == i)] + grp[i]
    }
    sum((grp - tot / length(grp))^2)
  }
  set.seed(5)
  for (it in 1:200) {
    nf <- sample(2:8, 1); m <- sample(1:6, 1)
    grps <- lapply(seq_len(nf), function(i) sample(1:50, sample(0:3, 1)))
    nms <- sample(1:40, m)
    x <- factor(sample(seq_len(nf), m, replace = TRUE), levels = seq_len(nf))
    tot <- sum(unlist(grps)) + sum(nms)
    expect_identical(gbif.range:::optme(x, nms, grps, tot), old(x, nms, grps, tot))
  }
})
