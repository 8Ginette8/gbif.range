# Offline: the shapefile lookup of the ecoregion functions (no download)

write_fake_layer <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  v <- terra::vect("POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0))", crs = "EPSG:4326")
  v$ECOREGION <- basename(path)
  terra::writeVector(v, path, overwrite = TRUE)
}

test_that("eco_hd_marine: both shapefiles in a sub-folder are found and returned", {
  d <- withr::local_tempdir()
  sub <- file.path(d, "eco_hd_marine", "DataPack", "01_Data")
  write_fake_layer(file.path(sub, "WCMC-036-MEOW-PPOW-2007-2012-NoCoast.shp"))
  write_fake_layer(file.path(sub, "WCMC-036-MEOW-PPOW-2007-2012.shp"))
  expect_equal(basename(gbif.range:::.ecoreg_shp(d, "eco_hd_marine")),
    "WCMC-036-MEOW-PPOW-2007-2012-NoCoast.shp")
  expect_equal(basename(gbif.range:::.ecoreg_shp(d, "eco_hd_marine", "coast")),
    "WCMC-036-MEOW-PPOW-2007-2012.shp")
  expect_length(gbif.range:::.ecoreg_shp(d, "eco_terra", "coast"), 0)
  # present locally: no download; the polygons not clipped to the coast are
  # returned, with the coast-clipped ones attached
  testthat::local_mocked_bindings(get_ecoreg = function(...) stop("no download expected"),
    .package = "gbif.range")
  v <- read_ecoreg("eco_hd_marine", save_dir = d)
  expect_equal(v$ECOREGION, "WCMC-036-MEOW-PPOW-2007-2012-NoCoast.shp")
  expect_equal(attr(v, "coast_clipped")$ECOREGION, "WCMC-036-MEOW-PPOW-2007-2012.shp")
  s <- read_ecoreg("eco_hd_marine", save_dir = d, format = "sf")
  expect_s4_class(attr(s, "coast_clipped"), "SpatVector")
})

test_that("a layer at the top of its folder is still found; a missing one gives NULL", {
  d <- withr::local_tempdir()
  write_fake_layer(file.path(d, "eco_terra", "tnc_terr_ecoregions.shp"))
  expect_length(gbif.range:::.ecoreg_shp(d, "eco_terra"), 1)
  expect_length(gbif.range:::.ecoreg_shp(d, "eco_fresh"), 0)
  testthat::local_mocked_bindings(get_ecoreg = function(...) invisible(NULL),
    .package = "gbif.range")
  expect_null(suppressMessages(read_ecoreg("eco_fresh", save_dir = d)))
})

test_that("read_ecoreg() checks 'format' before any download", {
  testthat::local_mocked_bindings(
    check_and_get_ecoreg = function(...) stop("download attempted"),
    .package = "gbif.range")
  expect_error(read_ecoreg("eco_terra", save_dir = tempdir(), format = "shp"),
    "'format' must be \"SpatVector\" or \"sf\"")
  expect_error(read_ecoreg("eco_terra", save_dir = tempdir(), format = NULL),
    "'format' must be")
})

test_that("get_ecoreg() raises the download timeout and restores it", {
  seen <- NULL
  testthat::local_mocked_bindings(
    download.file = function(...) { seen <<- getOption("timeout"); stop("offline") },
    .package = "utils")
  old <- options(timeout = 60); on.exit(options(old), add = TRUE)
  expect_message(get_ecoreg("eco_terra", save_dir = file.path(tempdir(), "eco_to")),
    "Failed to download")
  expect_equal(seen, 1200)
  expect_equal(getOption("timeout"), 60)
})

test_that("get_ecoreg(): a wrong name gives one message listing the layers", {
  e <- tryCatch(get_ecoreg("eco_tera", save_dir = tempdir()), error = identity)
  expect_equal(conditionMessage(e), paste0("Ecoregion 'eco_tera' not found. ",
    "Available ecoregions are: ", paste(vapply(ecoreg_list, `[[`, "", "filename"),
    collapse = ", ")))
})

test_that("get_ecoreg(): a damaged download is removed, existing files kept", {
  sd <- file.path(tempdir(), "eco_bad_zip")
  unlink(sd, recursive = TRUE); dir.create(sd)
  testthat::local_mocked_bindings(
    download.file = function(url, destfile, ...) { writeLines("not a zip", destfile); 0L },
    .package = "utils")
  # not a zip: message, zip removed, no folder left, read_ecoreg() gives NULL
  expect_message(x <- read_ecoreg("eco_terra", save_dir = sd), "Failed to unzip: eco_terra")
  expect_null(x)
  expect_false(file.exists(file.path(sd, "eco_terra.zip")))
  expect_false(dir.exists(file.path(sd, "eco_terra")))
  # partly unpacked into a folder that already held a user file
  dir.create(file.path(sd, "eco_terra"))
  writeLines("mine", file.path(sd, "eco_terra", "keep.txt"))
  testthat::local_mocked_bindings(
    unzip = function(zipfile, files = NULL, overwrite = TRUE, junkpaths = FALSE, exdir = ".") {
      writeLines("part", file.path(exdir, "part.dbf")); stop("truncated archive")
    },
    .package = "zip")
  msgs <- testthat::capture_messages(x <- read_ecoreg("eco_terra", save_dir = sd))
  expect_true(any(grepl("truncated archive", msgs)))
  expect_true(any(grepl("Could not obtain 'eco_terra'", msgs)))
  expect_null(x)
  expect_true(file.exists(file.path(sd, "eco_terra", "keep.txt")))
  expect_false(file.exists(file.path(sd, "eco_terra", "part.dbf")))
})
