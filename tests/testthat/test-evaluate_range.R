# Tests for evaluate_range(), built on the reproductions of GitHub issue #28

# Range map of the issue: 10 x 10 cells, present in rows/cols 2-6, NA elsewhere
issue28_eco <- function() {
  eco <- terra::rast(xmin = 0, xmax = 10, ymin = 0, ymax = 10, resolution = 1,
    crs = "epsg:4326")
  terra::values(eco) <- NA
  eco[2:6, 2:6] <- 1
  eco
}

eval_quiet <- function(root, val_dir, eco_dir, ...) {
  evaluate_range(root_dir = root, valData_dir = val_dir, ecoRM_dir = eco_dir,
    valData_type = "TIFF", verbose = FALSE, print_map = FALSE, ...)
}

test_that("evaluate_range: different extents give the aligned result (#28, A/B example)", {
  root <- file.path(tempdir(), "demo1")
  unlink(root, recursive = TRUE); dir.create(root)
  for (d in c("eco", "ecoA", "valA", "valB")) dir.create(file.path(root, d))
  eco <- issue28_eco()
  terra::writeRaster(eco, file.path(root, "eco", "Testus_species.tif"))
  val <- terra::rast(xmin = 3, xmax = 13, ymin = 3, ymax = 13, resolution = 1,
    crs = "epsg:4326")
  terra::values(val) <- NA; val[1:8, 1:8] <- 0; val[2:5, 2:5] <- 1
  terra::writeRaster(val, file.path(root, "valB", "Testus_species.tif"))
  comb <- terra::ext(0, 13, 0, 13) # same data, pre-aligned (control)
  terra::writeRaster(terra::extend(val, comb), file.path(root, "valA", "Testus_species.tif"))
  terra::writeRaster(terra::extend(eco, comb), file.path(root, "ecoA", "Testus_species.tif"))

  a <- eval_quiet(root, "valA", "ecoA")
  b <- eval_quiet(root, "valB", "eco")
  cols <- c("nbr_pres", "nbr_false_pres", "Prec_ecoRM", "Sen_ecoRM",
    "Spec_ecoRM", "TSS_ecoRM")
  expect_equal(b$df_eval[, cols], a$df_eval[, cols])
  expect_equal(sum(!is.na(terra::values(a$overlay_list[[1]]))), 64)
  expect_equal(sum(!is.na(terra::values(b$overlay_list[[1]]))), 64)
  # The issue's control values (aligned maps)
  expect_equal(b$df_eval$nbr_pres, 16)
  expect_equal(b$df_eval$nbr_false_pres, 10)
  expect_equal(b$df_eval$TSS_ecoRM, 2 / 16 + 38 / 48 - 1)
})

test_that("evaluate_range: continuous validation maps use 'threshold' (#28, runif example)", {
  p <- file.path(tempdir(), "demo2")
  unlink(p, recursive = TRUE); dir.create(p)
  dir.create(file.path(p, "eco")); dir.create(file.path(p, "val"))
  eco <- issue28_eco()
  terra::writeRaster(eco, file.path(p, "eco", "Testus_species.tif"))
  set.seed(7); val <- eco; terra::values(val) <- stats::runif(100, 0.01, 0.99)
  terra::writeRaster(val, file.path(p, "val", "Testus_species.tif"))

  r <- eval_quiet(p, "val", "eco")
  expect_gt(r$df_eval$nbr_pres, 0)
  expect_true(is.finite(r$df_eval$TSS_ecoRM))
  expect_equal(r$df_eval$nbr_pres, sum(terra::values(val) >= 0.5))
  expect_equal(eval_quiet(p, "val", "eco", threshold = 0.9)$df_eval$nbr_pres,
    sum(terra::values(val) >= 0.9))

  # 0/1 maps: same result for any threshold
  bin <- terra::ifel(val >= 0.5, 1, 0)
  dir.create(file.path(p, "bin"))
  terra::writeRaster(bin, file.path(p, "bin", "Testus_species.tif"))
  cols <- c("nbr_pres", "Prec_ecoRM", "Sen_ecoRM", "Spec_ecoRM", "TSS_ecoRM")
  expect_equal(eval_quiet(p, "bin", "eco", threshold = 0.2)$df_eval[, cols],
    eval_quiet(p, "bin", "eco")$df_eval[, cols])
  expect_equal(eval_quiet(p, "bin", "eco")$df_eval[, cols], r$df_eval[, cols])

  # Values outside [0, 1] stop; so does a threshold outside (0, 1]
  dir.create(file.path(p, "pct"))
  terra::writeRaster(val * 100, file.path(p, "pct", "Testus_species.tif"))
  expect_error(eval_quiet(p, "pct", "eco"), "values outside \\[0, 1\\]")
  expect_error(eval_quiet(p, "bin", "eco", threshold = 0), "'threshold'")
})

test_that("evaluate_range: species names are matched exactly (#28, Plantago example)", {
  src <- system.file("extdata", package = "gbif.range")
  root <- file.path(tempdir(), "demo3")
  unlink(root, recursive = TRUE); dir.create(root)
  dir.create(file.path(root, "EcoRM")); dir.create(file.path(root, "SDM"))
  file.copy(file.path(src, "EcoRM", "Plantago_alpina.tif"),
    file.path(root, "EcoRM", "Plantago_alpina.tif"))
  file.copy(file.path(src, "SDM", "Plantago_alpina.tif"),
    file.path(root, "SDM", "Plantago_alpina.tif"))
  terra::writeRaster(terra::flip(terra::rast(file.path(src, "EcoRM", "Plantago_alpina.tif"))),
    file.path(root, "EcoRM", "Plantago_alpina_minor.tif"))
  terra::writeRaster(terra::flip(terra::rast(file.path(src, "SDM", "Plantago_alpina.tif"))),
    file.path(root, "SDM", "Plantago_alpina_minor.tif"))

  r <- eval_quiet(root, "SDM", "EcoRM")
  expect_equal(nrow(r$df_eval), 2)
  expect_setequal(r$df_eval$species, c("Plantago_alpina", "Plantago_alpina_minor"))
  # Plantago_alpina gives the same result as alone in the packaged example
  alone <- eval_quiet(src, "SDM", "EcoRM")$df_eval
  cols <- c("nbr_pres", "Prec_ecoRM", "Sen_ecoRM", "Spec_ecoRM", "TSS_ecoRM")
  expect_equal(unlist(r$df_eval[r$df_eval$species == "Plantago_alpina", cols]),
    unlist(alone[alone$species == "Plantago_alpina", cols]))
})

test_that("evaluate_range: presence-only validation data warn without a mask", {
  p <- file.path(tempdir(), "demo4")
  unlink(p, recursive = TRUE); dir.create(p)
  dir.create(file.path(p, "eco")); dir.create(file.path(p, "val"))
  eco <- issue28_eco()
  terra::writeRaster(eco, file.path(p, "eco", "Testus_species.tif"))
  val <- eco; terra::values(val) <- NA; val[3:7, 3:7] <- 1 # presences and NA only
  terra::writeRaster(val, file.path(p, "val", "Testus_species.tif"))

  expect_warning(r <- eval_quiet(p, "val", "eco"),
    "Testus_species: no absences in the validation data; Spec and TSS are NaN. Give a mask to define absences.",
    fixed = TRUE)
  expect_true(is.nan(r$df_eval$Spec_ecoRM))
  expect_true(is.nan(r$df_eval$TSS_ecoRM))

  m <- eco; terra::values(m) <- 1
  expect_no_warning(r2 <- eval_quiet(p, "val", "eco", mask = m))
  expect_true(is.finite(r2$df_eval$TSS_ecoRM))
  # 25 range cells, 25 validation presences, 16 shared, 100 cells in the mask
  expect_equal(r2$df_eval$TSS_ecoRM, 16 / 25 + 66 / 75 - 1)
})

test_that("evaluate_range: the packaged tiger validation map has absences", {
  src <- system.file("extdata", package = "gbif.range")
  val <- terra::rast(file.path(src, "SDM", "Panthera_tigris.tif"))
  expect_setequal(stats::na.omit(unique(terra::values(val)[, 1])), c(0, 1))
  # Cells whose centre lies at sea are NA, presences included
  land <- terra::rasterize(terra::vect(file.path(src, "world_countries.shp")),
    val, field = 1)
  expect_true(all(is.na(terra::values(val)[is.na(terra::values(land)), 1])))
  expect_equal(as.vector(table(terra::values(val)[, 1])), c(1971, 472))
  res <- suppressWarnings(evaluate_range(root_dir = src, valData_dir = "SDM",
    ecoRM_dir = "EcoRM", verbose = FALSE, print_map = FALSE,
    valData_type = "TIFF", mask = NULL, res_fact = NULL))
  tiger <- res$df_eval[res$df_eval$species == "Panthera_tigris", ]
  expect_equal(tiger$Prec_ecoRM, 0.7768, tolerance = 1e-3)
  expect_equal(tiger$Sen_ecoRM, 0.6455, tolerance = 1e-3)
  expect_equal(tiger$Spec_ecoRM, 0.9556, tolerance = 1e-3)
  expect_equal(tiger$TSS_ecoRM, 0.6011, tolerance = 1e-3)
})

test_that("evaluate_range: a validation map in another CRS is not cropped to the range map", {
  p <- file.path(tempdir(), "demo5"); unlink(p, recursive = TRUE); dir.create(p)
  dir.create(file.path(p, "eco")); dir.create(file.path(p, "val"))
  # range map: 4 x 4 degrees, presence everywhere; validation map (metres)
  # 16 x 4 degrees: presences over 4 x 4 inside and 12 x 4 beyond the range map
  eco <- terra::rast(xmin = 0, xmax = 4, ymin = 0, ymax = 4, resolution = 0.5,
    crs = "EPSG:4326"); terra::values(eco) <- 1
  terra::writeRaster(eco, file.path(p, "eco", "Testus_species.tif"))
  ll <- terra::rast(xmin = 0, xmax = 16, ymin = 0, ymax = 4, resolution = 0.5,
    crs = "EPSG:4326"); terra::values(ll) <- 1
  val <- terra::project(ll, "EPSG:3857", method = "near")
  terra::writeRaster(val, file.path(p, "val", "Testus_species.tif"))
  r <- suppressWarnings(eval_quiet(p, "val", "eco"))   # no absences: Spec NaN
  expect_lt(r$df_eval$Sen_ecoRM, 0.4)        # 1.00 when cropped; ~0.25 expected
  expect_gt(r$df_eval$Sen_ecoRM, 0.15)
  # the same CRS written differently does not trigger a projection
  val2 <- ll; terra::crs(val2) <- "+proj=longlat +datum=WGS84 +no_defs"
  dir.create(file.path(p, "val2"))
  terra::writeRaster(val2, file.path(p, "val2", "Testus_species.tif"))
  testthat::local_mocked_bindings(.eval_project = function(...) stop("projected"),
    .package = "gbif.range")
  expect_no_error(r2 <- suppressWarnings(eval_quiet(p, "val2", "eco")))
  expect_equal(r2$df_eval$Sen_ecoRM, 0.25)
})

test_that("evaluate_range: names ignore the batch prefix and '_' vs spaces; clear stops", {
  p <- file.path(tempdir(), "demo6"); unlink(p, recursive = TRUE); dir.create(p)
  for (d in c("eco", "val", "val_other", "eco_dup")) dir.create(file.path(p, d))
  eco <- issue28_eco()
  terra::writeRaster(eco, file.path(p, "eco", "range_speciesKey_5219404_Testus_species.tif"))
  val <- eco; terra::values(val) <- 0; val[2:6, 2:6] <- 1
  terra::writeRaster(val, file.path(p, "val", "Testus species.tif"))
  r <- eval_quiet(p, "val", "eco")
  expect_equal(r$df_eval$species, "Testus_species")
  expect_equal(r$df_eval$TSS_ecoRM, 1)
  terra::writeRaster(val, file.path(p, "val_other", "Otherus_species.tif"))
  expect_error(eval_quiet(p, "val_other", "eco"),
    "No species name in common between the range maps \\(e.g. 'Testus_species'\\) and the validation data \\(e.g. 'Otherus_species'\\)")
  terra::writeRaster(eco, file.path(p, "eco_dup", "Testus_species.tif"))
  terra::writeRaster(eco, file.path(p, "eco_dup", "Testus species.tif"))
  expect_error(eval_quiet(p, "val", "eco_dup"), "give the same species name")
  dir.create(file.path(p, "empty"))
  expect_error(eval_quiet(p, "empty", "eco"), "No validation data found")
  # the match message counts the validation species
  expect_message(evaluate_range(p, "val", "eco", "TIFF", verbose = TRUE, print_map = FALSE),
    "100.00% \\(1 of 1\\) of the validation species have a range map")
})

test_that("evaluate_range: shapefile with a mask; print_map without verbose", {
  p <- file.path(tempdir(), "demo7"); unlink(p, recursive = TRUE); dir.create(p)
  dir.create(file.path(p, "eco")); dir.create(file.path(p, "shp"))
  eco <- issue28_eco()
  terra::writeRaster(eco, file.path(p, "eco", "Testus_species.tif"))
  v <- terra::as.polygons(terra::ext(2, 7, 2, 7), crs = "EPSG:4326")
  v$sci_name <- "Testus species"
  terra::writeVector(v, file.path(p, "shp", "val.shp"))
  m <- eco; terra::values(m) <- 1
  expect_silent(r <- evaluate_range(p, "shp", "eco", "SHP", verbose = FALSE,
    print_map = TRUE, mask = m))
  expect_true(is.finite(r$df_eval$TSS_ecoRM))
  expect_equal(r$df_eval$nbr_pres, 25)
  expect_true(file.exists(file.path(p, "eval_output", "Evaluation_map_Testus_species.pdf")))
})

test_that("evaluate_range: with a mask, NA cells are absences only in presence-only maps", {
  p <- file.path(tempdir(), "demo8"); unlink(p, recursive = TRUE); dir.create(p)
  for (d in c("eco", "bin", "cont")) dir.create(file.path(p, d))
  eco <- issue28_eco()
  terra::writeRaster(eco, file.path(p, "eco", "Testus_species.tif"))
  m <- eco; terra::values(m) <- 1
  # 0/1 map with NA: the NA cells are not evaluated
  bin <- eco; terra::values(bin) <- NA; bin[1:5, ] <- 0; bin[2:6, 2:6] <- 1
  terra::writeRaster(bin, file.path(p, "bin", "Testus_species.tif"))
  rb <- eval_quiet(p, "bin", "eco", mask = m)
  n.eval <- sum(!is.na(terra::values(rb$overlay_list[[1]])))
  expect_equal(n.eval, sum(!is.na(terra::values(bin))))
  # continuous map with NA: same rule (they were absences before)
  cont <- bin; cont[cont == 1] <- 0.8; cont[cont == 0] <- 0.2
  terra::writeRaster(cont, file.path(p, "cont", "Testus_species.tif"))
  rc <- eval_quiet(p, "cont", "eco", mask = m)
  expect_equal(sum(!is.na(terra::values(rc$overlay_list[[1]]))), n.eval)
  expect_equal(rc$df_eval$TSS_ecoRM, rb$df_eval$TSS_ecoRM)
})
