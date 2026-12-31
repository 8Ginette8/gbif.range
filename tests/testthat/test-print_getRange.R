# Short print of getRange objects

pr_case <- function() {
  occ <- expand.grid(decimalLongitude = 20:24, decimalLatitude = 0:2)
  occ$input_search <- "Fakus testus"
  p <- function(x0, x1) terra::as.polygons(terra::ext(x0, x1, -10, 10), crs = "EPSG:4326")
  eco <- rbind(p(10, 22.5), p(22.5, 40)); eco$ECO_NAME <- c("one", "two")
  list(occ = occ, eco = eco)
}

test_that("print shows a short summary for the three formats", {
  k <- pr_case()
  for (f in c("SpatVector", "sf", "SpatRaster")) {
    r <- get_range(k$occ, k$eco, "ECO_NAME", format = f, verbose = FALSE)
    out <- utils::capture.output(print(r))
    expect_length(out, 4)
    expect_equal(out[1], "gbif.range map: Fakus testus (balanced)")
    expect_equal(out[2], "15 locations used, 0 outside, 0 isolated")
    expect_equal(out[4], "See $rangeOutput, $diagnostics, $init.args")
    expect_match(out[3], switch(f, SpatVector = "^2 ecoregions, polygons \\(SpatVector\\)$",
      sf = "^2 ecoregions, polygons \\(sf\\)$",
      SpatRaster = "^2 ecoregions, raster at 0.1 degree \\(SpatRaster\\)$"))
    expect_identical(utils::capture.output(r), out)   # auto-print
  }
})

test_that("outside and isolated records are counted apart", {
  k <- pr_case()
  occ <- rbind(k$occ, data.frame(decimalLongitude = 60, decimalLatitude = 0,
    input_search = "Fakus testus"))
  r <- get_range(occ, k$eco, "ECO_NAME", verbose = FALSE)
  out <- utils::capture.output(print(r))
  expect_equal(out[2], "15 locations used, 1 outside, 0 isolated")
})

test_that("print works for NULL diagnostics and an empty object; fields unchanged", {
  k <- pr_case()
  r <- get_range(k$occ, k$eco, "ECO_NAME", verbose = FALSE)
  old <- getRange$new(init.args = r$init.args, rangeOutput = r$rangeOutput,
    diagnostics = NULL)
  out <- utils::capture.output(print(old))
  expect_equal(out[1], "gbif.range map: Fakus testus (balanced)")
  expect_match(out[2], "No diagnostics")
  expect_match(out[3], "polygons \\(SpatVector\\)")
  e <- getRange$new()
  expect_no_error(out <- utils::capture.output(print(e)))
  expect_match(out[1], "empty")
  # unnamed species
  occ <- k$occ; occ$input_search <- NULL
  r2 <- get_range(occ, k$eco, "ECO_NAME", format = "SpatRaster", verbose = FALSE)
  expect_match(utils::capture.output(print(r2))[1], "\\(unnamed\\)")
  # fields, str() and saveRDS / readRDS as before
  expect_setequal(names(getRange$fields()), c("init.args", "rangeOutput", "diagnostics"))
  expect_no_error(utils::capture.output(utils::str(r)))
  f <- tempfile(fileext = ".rds"); saveRDS(r, f); r3 <- readRDS(f)
  expect_identical(r3$diagnostics, r$diagnostics)
  # a terra object read back without unwrap(): printing still works
  expect_no_error(o3 <- utils::capture.output(print(r3)))
  expect_equal(o3[2], utils::capture.output(print(r))[2])
})
