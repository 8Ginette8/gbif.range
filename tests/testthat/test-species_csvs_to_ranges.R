test_that("species_csvs_to_ranges builds offline ranges from split occurrence files", {
  input_file <- occ_fixture_path()
  split_dir <- file.path(tempdir(), "gbif_species_split")
  occ_dir <- file.path(tempdir(), "gbif_occ_min")
  range_dir <- file.path(tempdir(), "gbif_ranges")
  unlink(split_dir, recursive = TRUE)
  unlink(occ_dir, recursive = TRUE)
  unlink(range_dir, recursive = TRUE)

  split_summary <- split_gbif_by_species(
    input_file = input_file,
    outdir = split_dir,
    chunk_size = 9,
    sep_in = "\t",
    sep_out = "\t",
    overwrite = TRUE,
    verbose = FALSE
  )

  # One enclosing polygon is enough to exercise the batch range path offline.
  ecoreg <- make_test_ecoreg(load_occ_fixture(), field = "ECO_NAME")

  range_summary <- species_csvs_to_ranges(
    species_dir = split_dir,
    ecoreg = ecoreg,
    ecoreg_name = "ECO_NAME",
    outdir = range_dir,
    occ_outdir = occ_dir,
    occ_save_as = "tsv",
    range_save_as = "rds",
    sep_in = "\t",
    overwrite = TRUE,
    format = "SpatVector",
    verbose = FALSE
  )

  expect_equal(nrow(range_summary), nrow(split_summary))
  expect_true(all(file.exists(range_summary$range_file)))
  expect_true(all(file.exists(range_summary$occ_file)))

  saved_obj <- readRDS(range_summary$range_file[1])
  restored_obj <- read_range_rds(range_summary$range_file[1])

  # Plain readRDS() should yield the packed plot-ready wrapper, while the
  # helper restores the underlying terra object for analysis.
  expect_true(inherits(saved_obj$rangeOutput, "gbifPackedSpatVector"))
  expect_true(inherits(restored_obj$rangeOutput, "SpatVector"))
  expect_gte(terra::nrow(restored_obj$rangeOutput), 1)

  plot_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(plot_file)
  on.exit({
    grDevices::dev.off()
    unlink(plot_file)
  }, add = TRUE)
  expect_no_error(plot(saved_obj$rangeOutput))
})

test_that("species_csvs_to_ranges resolves built-in ecoregion names", {
  input_file <- occ_fixture_path()
  split_dir <- file.path(tempdir(), "gbif_species_split_shortcut")
  range_dir <- file.path(tempdir(), "gbif_ranges_shortcut")
  unlink(split_dir, recursive = TRUE)
  unlink(range_dir, recursive = TRUE)

  split_gbif_by_species(
    input_file = input_file,
    outdir = split_dir,
    chunk_size = 12,
    sep_in = "\t",
    sep_out = "\t",
    overwrite = TRUE,
    verbose = FALSE
  )

  ecoreg <- make_test_ecoreg(load_occ_fixture(), field = "ECO_NAME")
  testthat::local_mocked_bindings(
    read_ecoreg = function(ecoreg_name, format = "SpatVector", save_dir = NULL) {
      ecoreg
    },
    .package = "gbif.range"
  )

  range_summary <- species_csvs_to_ranges(
    species_dir = split_dir,
    ecoreg = "eco_terra",
    ecoreg_name = "ECO_NAME",
    outdir = range_dir,
    range_save_as = "rds",
    sep_in = "\t",
    overwrite = TRUE,
    format = "SpatVector",
    verbose = FALSE
  )

  expect_equal(nrow(range_summary), 2)
  expect_true(all(file.exists(range_summary$range_file)))
})

test_that("one failing species does not stop the batch (#31, #29)", {
  split_dir <- file.path(tempdir(), "gbif_split_fail")
  range_dir <- file.path(tempdir(), "gbif_ranges_fail")
  unlink(c(split_dir, range_dir), recursive = TRUE)
  occ <- load_occ_fixture()
  occ <- occ[occ$species == "Crocuta crocuta", , drop = FALSE]
  # A species whose records all fall outside the ecoregion layer; its key
  # sorts first, so it is processed before the normal species
  bad <- occ[1:5, , drop = FALSE]
  bad$speciesKey <- 1000001
  bad$species <- "Aaa outside"
  bad$scientificName <- "Aaa outside"
  bad$decimalLongitude <- -100 + seq_len(5)
  bad$decimalLatitude <- 40 + seq_len(5)
  input_file <- tempfile(fileext = ".tsv")
  utils::write.table(rbind(bad, occ), input_file, sep = "\t", row.names = FALSE,
    quote = FALSE)
  split_gbif_by_species(input_file = input_file, outdir = split_dir,
    sep_in = "\t", sep_out = "\t", overwrite = TRUE, verbose = FALSE)
  ecoreg <- make_test_ecoreg(occ, field = "ECO_NAME")

  expect_message(
    res <- species_csvs_to_ranges(species_dir = split_dir, ecoreg = ecoreg,
      ecoreg_name = "ECO_NAME", outdir = range_dir, sep_in = "\t",
      overwrite = TRUE, format = "SpatVector", verbose = FALSE),
    "Skipping occurrences_speciesKey_1000001_Aaa_outside.csv: No occurrences within ecoregions"
  )
  expect_equal(nrow(res), 2)
  expect_equal(res$species_name, c("Aaa outside", "Crocuta crocuta"))
  expect_true(is.na(res$range_file[1]))
  expect_match(res$status[1], "^error: No occurrences within ecoregions")
  expect_equal(res$status[2], "ok")
  expect_true(file.exists(res$range_file[2]))
})

test_that("species without valid coordinates are listed as skipped", {
  split_dir <- file.path(tempdir(), "gbif_split_nocoord")
  range_dir <- file.path(tempdir(), "gbif_ranges_nocoord")
  unlink(c(split_dir, range_dir), recursive = TRUE)
  dir.create(split_dir)
  occ <- load_occ_fixture()
  occ <- occ[occ$species == "Crocuta crocuta", , drop = FALSE]
  nocoord <- occ[1:3, , drop = FALSE]
  nocoord$decimalLongitude <- NA
  utils::write.table(occ, file.path(split_dir,
    "occurrences_speciesKey_5218781_Crocuta_crocuta.csv"), sep = "\t",
    row.names = FALSE, quote = FALSE)
  utils::write.table(nocoord, file.path(split_dir,
    "occurrences_speciesKey_1000002_Bbb_nocoord.csv"), sep = "\t",
    row.names = FALSE, quote = FALSE, na = "")
  res <- species_csvs_to_ranges(species_dir = split_dir,
    ecoreg = make_test_ecoreg(occ, field = "ECO_NAME"), ecoreg_name = "ECO_NAME",
    outdir = range_dir, sep_in = "\t", overwrite = TRUE, format = "SpatVector",
    verbose = FALSE)
  expect_equal(res$status, c("skipped: no valid coordinates", "ok"))
  expect_equal(res$n_points[1], 0)
  expect_true(is.na(res$range_file[1]))
})

test_that("batch keeps the split file names; sparse species run (#29 example)", {
  fx <- read.delim(system.file("extdata", "occ_example_2sps.csv", package = "gbif.range"),
    sep = "\t", stringsAsFactors = FALSE)
  crocuta <- fx[fx$species == "Crocuta crocuta",
    c("speciesKey", "species", "scientificName", "decimalLongitude", "decimalLatitude")]
  rare <- data.frame(speciesKey = 999, species = "Zyzomys rarus",
    scientificName = "Zyzomys rarus (Test, 2020)",
    decimalLongitude = c(20.1, 20.5, 21.0), decimalLatitude = c(-20.1, -20.4, -21.0))
  f <- tempfile(fileext = ".tsv")
  utils::write.table(rbind(crocuta, rare), f, sep = "\t", row.names = FALSE, quote = FALSE)

  sdir <- file.path(tempdir(), "split_out")
  rdir <- file.path(tempdir(), "ranges_out")
  unlink(c(sdir, rdir), recursive = TRUE)
  split_summary <- split_gbif_by_species(input_file = f, outdir = sdir, verbose = FALSE)

  eco <- terra::vect("POLYGON((10 -30, 40 -30, 40 0, 10 0, 10 -30))", crs = "epsg:4326")
  eco <- cbind(eco, data.frame(ECO_NAME = "eco1"))
  res <- species_csvs_to_ranges(species_dir = sdir, ecoreg = eco, ecoreg_name = "ECO_NAME",
    outdir = rdir, verbose = FALSE)

  expect_equal(nrow(res), 2)
  expect_equal(res$status, c("ok", "ok"))
  expect_equal(res$species_name, c("Crocuta crocuta", "Zyzomys rarus"))
  split_summary <- split_summary[order(basename(split_summary$species_file)), ]
  expect_equal(res$species_name, split_summary$species_name)
  expect_equal(
    basename(res$range_file),
    sub("^occurrences_", "range_", sub("\\.csv$", ".rds",
      basename(split_summary$species_file)))
  )
  expect_equal(basename(res$range_file[1]),
    "range_speciesKey_5218781_Crocuta_crocuta.rds")
})

test_that("batch completes on the #31 example file (eco_terra)", {
  skip_on_cran()
  skip_if_offline()
  # The reporter's file, verbatim: the authors are not quoted, so their commas
  # shift the columns and no record keeps valid coordinates
  input_file <- tempfile("occ_example_2sps_bug", fileext = ".csv")
  writeLines(c(
    "speciesKey,species,scientificName,decimalLongitude,decimalLatitude,",
    "5218781,Crocuta crocuta,Crocuta crocuta (Erxleben, 1777),37.260621,-2.65267",
    "5218781,Crocuta crocuta,Crocuta crocuta (Erxleben, 1777),31.398135,-24.833078",
    "5218781,Crocuta crocuta,Crocuta crocuta (Erxleben, 1777),31.916485,-24.959915",
    "5218781,Crocuta crocuta,Crocuta crocuta (Erxleben, 1777),36.801895,-1.362968",
    "5218781,Crocuta crocuta,Crocuta crocuta (Erxleben, 1777),38.062172,-2.976782",
    "5218781,Crocuta crocuta,Crocuta crocuta (Erxleben, 1777),-3.502679,50.46745",
    "5218777,Hyaena hyaena,Hyaena hyaena (Linnaeus, 1758),35.02466,29.873839",
    "5218777,Hyaena hyaena,Hyaena hyaena (Linnaeus, 1758),35.301089,30.862596",
    "5218777,Hyaena hyaena,Hyaena hyaena hyaena (Linnaeus, 1758),72.008891,22.008833",
    "5218777,Hyaena hyaena,Hyaena hyaena (Linnaeus, 1758),34.612044,31.145781",
    "5218777,Hyaena hyaena,Hyaena hyaena (Linnaeus, 1758),35.01792,30.802237",
    "5218777,Hyaena hyaena,Hyaena hyaena (Linnaeus, 1758),35.350736,31.842012",
    "10001074,Heilipodus bifenestratus,Heilipodus bifenestratus Rheinheimer,2017,-53.23477,3.92404"
  ), input_file)
  # Older data.table versions cannot read this irregular header
  hdr <- tryCatch(data.table::fread(input_file, sep = ",", nrows = 0, fill = TRUE,
    showProgress = FALSE), error = function(e) NULL)
  skip_if(is.null(hdr), "data.table cannot read the header of this file (version too old)")

  split_dir <- file.path(tempdir(), "gbif_repro_split")
  range_dir <- file.path(tempdir(), "gbif_repro_ranges")
  unlink(c(split_dir, range_dir), recursive = TRUE)
  split_gbif_by_species(input_file = input_file, outdir = split_dir,
    chunk_size = 100, sep_in = ",", sep_out = "\t", overwrite = TRUE, verbose = FALSE)
  range_summary <- species_csvs_to_ranges(species_dir = split_dir,
    ecoreg = "eco_terra", ecoreg_name = "ECO_NAME", outdir = range_dir,
    range_save_as = "rds", overwrite = TRUE, verbose = FALSE)

  expect_equal(nrow(range_summary), 3)
  expect_setequal(range_summary$species_name,
    c("Crocuta crocuta", "Hyaena hyaena", "Heilipodus bifenestratus"))
  expect_equal(range_summary$status, rep("skipped: no valid coordinates", 3))
  expect_true(all(is.na(range_summary$range_file)))
})

test_that("batch gives ranges on the #31 example with the authors quoted (eco_terra)", {
  skip_on_cran()
  skip_if_offline()
  # What the reporter meant: same records, the authors quoted, so the columns
  # stay in place and every species gets a range
  input_file <- tempfile("occ_example_2sps_quoted", fileext = ".csv")
  writeLines(c(
    "speciesKey,species,scientificName,decimalLongitude,decimalLatitude",
    '5218781,Crocuta crocuta,"Crocuta crocuta (Erxleben, 1777)",37.260621,-2.65267',
    '5218781,Crocuta crocuta,"Crocuta crocuta (Erxleben, 1777)",31.398135,-24.833078',
    '5218781,Crocuta crocuta,"Crocuta crocuta (Erxleben, 1777)",31.916485,-24.959915',
    '5218781,Crocuta crocuta,"Crocuta crocuta (Erxleben, 1777)",36.801895,-1.362968',
    '5218781,Crocuta crocuta,"Crocuta crocuta (Erxleben, 1777)",38.062172,-2.976782',
    '5218781,Crocuta crocuta,"Crocuta crocuta (Erxleben, 1777)",-3.502679,50.46745',
    '5218777,Hyaena hyaena,"Hyaena hyaena (Linnaeus, 1758)",35.02466,29.873839',
    '5218777,Hyaena hyaena,"Hyaena hyaena (Linnaeus, 1758)",35.301089,30.862596',
    '5218777,Hyaena hyaena,"Hyaena hyaena hyaena (Linnaeus, 1758)",72.008891,22.008833',
    '5218777,Hyaena hyaena,"Hyaena hyaena (Linnaeus, 1758)",34.612044,31.145781',
    '5218777,Hyaena hyaena,"Hyaena hyaena (Linnaeus, 1758)",35.01792,30.802237',
    '5218777,Hyaena hyaena,"Hyaena hyaena (Linnaeus, 1758)",35.350736,31.842012',
    '10001074,Heilipodus bifenestratus,"Heilipodus bifenestratus Rheinheimer, 2017",-53.23477,3.92404'
  ), input_file)

  split_dir <- file.path(tempdir(), "gbif_repro_split_quoted")
  range_dir <- file.path(tempdir(), "gbif_repro_ranges_quoted")
  unlink(c(split_dir, range_dir), recursive = TRUE)
  split_gbif_by_species(input_file = input_file, outdir = split_dir,
    chunk_size = 100, sep_in = ",", sep_out = "\t", overwrite = TRUE, verbose = FALSE)
  range_summary <- species_csvs_to_ranges(species_dir = split_dir,
    ecoreg = "eco_terra", ecoreg_name = "ECO_NAME", outdir = range_dir,
    range_save_as = "rds", overwrite = TRUE, verbose = FALSE)

  expect_equal(nrow(range_summary), 3)
  expect_setequal(range_summary$species_name,
    c("Crocuta crocuta", "Hyaena hyaena", "Heilipodus bifenestratus"))
  expect_equal(range_summary$status, rep("ok", 3))
  expect_true(all(file.exists(range_summary$range_file)))
})

test_that("removed get_range() arguments stop the batch before any species", {
  # Checked first: the folder does not even need to exist
  expect_error(
    species_csvs_to_ranges(species_dir = file.path(tempdir(), "no_such_dir"),
      ecoreg = "eco_terra", degrees_outlier = 3, verbose = FALSE),
    "'degrees_outlier' was removed in gbif.range 2.0.0")
})

test_that("rds files drop an elevation SpatRaster and the note says so", {
  outdir <- file.path(tempdir(), "gbif_rds_elev")
  unlink(outdir, recursive = TRUE); dir.create(outdir)
  poly <- terra::vect("POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0))", crs = "EPSG:4326")
  dem <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 1, ymin = 0, ymax = 1,
    vals = 1:4)
  save_one <- function(elev, key) {
    r <- getRange$new(init.args = list(ecoreg = poly, elevation = elev),
      rangeOutput = poly, diagnostics = list(strategy = "balanced", c = 1))
    gbif.range:::gbif_save_range_output(r, outdir, key, "Sp a", "rds", TRUE)
  }
  f1 <- save_one(dem, 1)
  expect_message(x1 <- read_range_rds(f1), paste0("the ecoregion layer and the ",
    "elevation SpatRaster were not saved in the file\\. Give them with ",
    "read_range_rds\\(file, ecoreg = \\.\\.\\., elevation = \\.\\.\\.\\)"))
  expect_true("elevation" %in% names(x1$init.args))
  expect_null(x1$init.args$elevation)
  # diagnostics are saved and restored
  expect_equal(x1$diagnostics, list(strategy = "balanced", c = 1))
  # files written before 2.0.0 (no diagnostics) read with NULL
  old <- readRDS(f1); old$diagnostics <- NULL; old$not_saved <- NULL
  f0 <- file.path(outdir, "old.rds"); saveRDS(old, f0)
  x0 <- suppressMessages(read_range_rds(f0))
  expect_null(x0$diagnostics)
  # elevation = TRUE is kept and not mentioned
  f2 <- save_one(TRUE, 2)
  m <- testthat::capture_messages(x2 <- read_range_rds(f2))
  expect_false(any(grepl("elevation", m)))
  expect_true(x2$init.args$elevation)
  # layers given back: put in init.args, no note
  expect_no_message(x3 <- read_range_rds(f1, ecoreg = poly, elevation = dem))
  expect_s4_class(x3$init.args$ecoreg, "SpatVector")
  expect_s4_class(x3$init.args$elevation, "SpatRaster")
  # only the layer still missing is named
  expect_message(read_range_rds(f1, ecoreg = poly),
    "the elevation SpatRaster was not saved.*read_range_rds\\(file, elevation = \\.\\.\\.\\)")
  # a DEM for a range built without one is ignored
  expect_warning(x4 <- read_range_rds(f2, ecoreg = poly, elevation = dem),
    "'elevation' ignored")
  expect_true(x4$init.args$elevation)
  # the coast-clipped polygons attached to the layer survive
  eco <- poly; attr(eco, "coast_clipped") <- poly
  x5 <- read_range_rds(f2, ecoreg = eco)
  expect_s4_class(attr(x5$init.args$ecoreg, "coast_clipped"), "SpatVector")
})

test_that("cv_range() on a re-read .rds file gives the same result as on the original", {
  occ <- single_species_occ(species = "Crocuta crocuta", n = 15)
  eco <- make_test_ecoreg(occ, field = "ECO_NAME")
  r <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  outdir <- file.path(tempdir(), "gbif_rds_cv")
  unlink(outdir, recursive = TRUE); dir.create(outdir)
  f <- gbif.range:::gbif_save_range_output(r, outdir, 1, "Crocuta crocuta", "rds", TRUE)
  x <- read_range_rds(f, ecoreg = eco)
  expect_equal(x$diagnostics, r$diagnostics)
  cv0 <- suppressMessages(cv_range(r, seed = 3, verbose = FALSE))
  cv1 <- suppressMessages(cv_range(x, seed = 3, verbose = FALSE))
  expect_equal(cv1, cv0)
})

test_that("range_save_as sets the format; a conflicting format stops early", {
  nodir <- file.path(tempdir(), "no_such_dir")
  expect_error(species_csvs_to_ranges(nodir, ecoreg = "eco_terra",
    range_save_as = "tif", format = "SpatVector", verbose = FALSE),
    "range_save_as = 'tif' saves rasters")
  expect_error(species_csvs_to_ranges(nodir, ecoreg = "eco_terra",
    range_save_as = "gpkg", format = "SpatRaster", verbose = FALSE),
    "range_save_as = 'gpkg' saves polygons")

  split_dir <- file.path(tempdir(), "gbif_split_fmt")
  unlink(split_dir, recursive = TRUE)
  split_gbif_by_species(input_file = occ_fixture_path(), outdir = split_dir,
    sep_in = "\t", sep_out = "\t", overwrite = TRUE, verbose = FALSE)
  ecoreg <- make_test_ecoreg(load_occ_fixture(), field = "ECO_NAME")
  run <- function(type) {
    out <- file.path(tempdir(), paste0("gbif_ranges_fmt_", type))
    unlink(out, recursive = TRUE)
    species_csvs_to_ranges(split_dir, ecoreg = ecoreg, ecoreg_name = "ECO_NAME",
      outdir = out, range_save_as = type, sep_in = "\t", overwrite = TRUE,
      verbose = FALSE)
  }
  # no format given: tif gets rasters, gpkg polygons
  tif <- run("tif")
  expect_true(all(tif$status == "ok"))
  expect_true(all(grepl("\\.tif$", tif$range_file) & file.exists(tif$range_file)))
  expect_s4_class(terra::rast(tif$range_file[1]), "SpatRaster")
  gpkg <- run("gpkg")
  expect_true(all(gpkg$status == "ok"))
  expect_true(all(grepl("\\.gpkg$", gpkg$range_file) & file.exists(gpkg$range_file)))
  expect_gte(nrow(terra::vect(gpkg$range_file[1])), 1)
})

test_that("a built-in layer that can't be obtained stops once, outputs kept", {
  split_dir <- file.path(tempdir(), "gbif_split_noeco")
  range_dir <- file.path(tempdir(), "gbif_ranges_noeco")
  unlink(c(split_dir, range_dir), recursive = TRUE)
  split_gbif_by_species(input_file = occ_fixture_path(), outdir = split_dir,
    sep_in = "\t", sep_out = "\t", overwrite = TRUE, verbose = FALSE)
  dir.create(range_dir)
  old <- file.path(range_dir, "range_speciesKey_1_Old.rds")
  saveRDS(1, old)
  testthat::local_mocked_bindings(
    read_ecoreg = function(ecoreg_name, format = "SpatVector", save_dir = NULL) NULL,
    .package = "gbif.range")
  expect_error(species_csvs_to_ranges(split_dir, ecoreg = "eco_terra",
    ecoreg_name = "ECO_NAME", outdir = range_dir, sep_in = "\t",
    overwrite = TRUE, verbose = FALSE),
    "The ecoregion layer 'eco_terra' could not be obtained")
  expect_true(file.exists(old))     # existing outputs not removed
})

test_that("read_range_rds(): the ecoreg note is not fooled by 'ecoreg_name'", {
  outdir <- file.path(tempdir(), "gbif_rds_name"); unlink(outdir, recursive = TRUE)
  dir.create(outdir)
  poly <- terra::vect("POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0))", crs = "EPSG:4326")
  r <- getRange$new(init.args = list(ecoreg = poly, ecoreg_name = "ECO_NAME"),
    rangeOutput = poly)
  f <- gbif.range:::gbif_save_range_output(r, outdir, 1, "Sp a", "rds", TRUE)
  expect_message(x <- read_range_rds(f), "the ecoregion layer was not saved")
  expect_null(x$init.args[["ecoreg"]])
})
