test_that("get_range returns a range object for offline fixture data", {
  # One species and one enclosing ecoregion
  occ <- single_species_occ(species = "Crocuta crocuta", n = 15)
  ecoreg <- make_test_ecoreg(occ)

  range_obj <- get_range(
    occ_coord = occ,
    ecoreg = ecoreg,
    ecoreg_name = "ECO_NAME",
    format = "SpatVector",
    verbose = FALSE
  )

  # get_range() returns a reference object whose spatial output should be non-empty.
  expect_true(methods::is(range_obj, "getRange"))
  expect_true(inherits(range_obj$rangeOutput, "SpatVector"))
  expect_gte(nrow(as.data.frame(range_obj$rangeOutput)), 1)
})

# Two ecoregions ("west", "east") split at the records' median longitude
two_ecoreg <- function(occ) {
  b <- c(min(occ$decimalLongitude) - 5, max(occ$decimalLongitude) + 5,
    min(occ$decimalLatitude) - 5, max(occ$decimalLatitude) + 5)
  mid <- stats::median(occ$decimalLongitude)
  v <- rbind(terra::as.polygons(terra::ext(b[1], mid, b[3], b[4]), crs = "EPSG:4326"),
    terra::as.polygons(terra::ext(mid, b[2], b[3], b[4]), crs = "EPSG:4326"))
  v$ECO_NAME <- c("west", "east")
  v
}

test_that("adaptive (default): one feature per occupied ecoregion, diagnostics", {
  occ <- single_species_occ(species = "Crocuta crocuta", n = 15)
  eco <- two_ecoreg(occ)
  r <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  expect_equal(r$init.args$strategy, "balanced")
  out <- r$rangeOutput
  expect_s4_class(out, "SpatVector")
  expect_equal(sort(out$ECO_NAME), c("east", "west"))
  expect_equal(unique(out$species), "Crocuta crocuta")
  d <- r$diagnostics
  expect_equal(names(d), c("strategy", "extent_km", "locations", "outside",
    "isolated", "ecoregions"))                    # no coast cut, no elevation
  expect_equal(d$strategy, "balanced")
  expect_equal(names(d$ecoregions), c("ecoregion", "locations", "buffer_km", "type"))
  expect_equal(sort(d$ecoregions$ecoregion), c("east", "west"))
  expect_equal(sum(d$ecoregions$locations), d$locations - d$isolated)
  expect_true(all(d$ecoregions$type %in% c("buffer", "fill", "whole")))
  # sf and SpatRaster outputs
  expect_s3_class(get_range(occ, eco, "ECO_NAME", format = "sf", verbose = FALSE)$rangeOutput, "sf")
  expect_s4_class(get_range(occ, eco, "ECO_NAME", format = "SpatRaster", verbose = FALSE)$rangeOutput, "SpatRaster")
})

test_that("adaptive: the strategy scales the distances", {
  occ <- single_species_occ(species = "Crocuta crocuta", n = 15)
  eco <- two_ecoreg(occ)
  expect_equal(unname(unlist(gbif.range:::.RA$c[c("strict", "balanced", "inclusive")])),
    c(1.0, 1.6, 2.2))
  # r (before fill / whole) from the internal pipeline
  d <- lapply(c("strict", "balanced", "inclusive"), function(s)
    gbif.range:::.range_adaptive(occ, eco, "ECO_NAME", strategy = s))
  r_km <- vapply(d, function(x) sum(x$ecoregions$r_km), 0)
  expect_true(all(diff(r_km) > 0))
})

test_that("adaptive: one location, records outside the layer, nothing inside", {
  occ <- single_species_occ(species = "Crocuta crocuta", n = 15)
  eco <- two_ecoreg(occ)
  # a single location gives a range (1.9.2: 'Too few occurrences!')
  r1 <- get_range(occ[1, ], eco, "ECO_NAME", verbose = FALSE)
  expect_gt(nrow(r1$rangeOutput), 0)
  expect_equal(r1$diagnostics$locations, 1)
  # a record outside the layer is set aside and reported
  far <- occ[1, ]; far$decimalLongitude <- far$decimalLongitude + 60
  r2 <- get_range(rbind(occ, far), eco, "ECO_NAME", verbose = FALSE)
  expect_equal(r2$diagnostics$outside, 1)
  expect_equal(gbif.range:::.range_adaptive(rbind(occ, far), eco, "ECO_NAME")$outside,
    gbif.range:::.ra_key(gbif.range:::.ra_loc(far)))
  # no record inside: error
  expect_error(get_range(far, eco, "ECO_NAME", verbose = FALSE), "No occurrences within ecoregions")
})

test_that("adaptive: an isolated record is removed (farthest first)", {
  # 30 locations on a 1-degree grid plus one 25 degrees away, same ecoregion
  xy <- expand.grid(decimalLongitude = 20:25, decimalLatitude = 0:4)
  occ <- rbind(xy, data.frame(decimalLongitude = 50, decimalLatitude = 2))
  occ$input_search <- "Fakus testus"
  eco <- terra::as.polygons(terra::ext(10, 60, -10, 10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  r <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  expect_equal(r$diagnostics$isolated, 1)
  expect_equal(gbif.range:::.range_adaptive(occ, eco, "ECO_NAME")$isolated, "50 2")
})

test_that("arguments of gbif.range < 2.0.0 stop with a message", {
  occ <- single_species_occ(species = "Crocuta crocuta", n = 15)
  eco <- two_ecoreg(occ)
  expect_error(get_range(occ, eco, "ECO_NAME", degrees_outlier = 30),
    "'degrees_outlier' was removed in gbif.range 2.0.0.*install_version\\('gbif.range', '1.9.2'\\)")
  expect_error(get_range(occ, eco, "ECO_NAME", method = "legacy", dir_temp = tempdir()),
    "'method', 'dir_temp' were removed in gbif.range 2.0.0")
  expect_error(get_range(occ, eco, "ECO_NAME", colour = "red"), "unused argument")
})

test_that("manual overrides: fixed buffer, no isolation rule", {
  # 30 locations on a 1-degree grid plus one 25 degrees away
  xy <- expand.grid(decimalLongitude = 20:25, decimalLatitude = 0:4)
  occ <- rbind(xy, data.frame(decimalLongitude = 50, decimalLatitude = 2))
  eco <- terra::as.polygons(terra::ext(10, 60, -10, 10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  r0 <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  expect_equal(r0$diagnostics$isolated, 1)
  # outliers = TRUE keeps the far record
  r1 <- get_range(occ, eco, "ECO_NAME", outliers = TRUE, verbose = FALSE)
  expect_equal(r1$diagnostics$isolated, 0)
  expect_true(r1$init.args$outliers)
  expect_false(r0$init.args$outliers)                  # default: removed
  expect_gt(as.vector(terra::ext(r1$rangeOutput))[2], 50)
  # buffer = 50 km in every ecoregion, never a fill
  r2 <- get_range(occ, eco, "ECO_NAME", buffer = 50, verbose = FALSE)
  e <- r2$diagnostics$ecoregions
  expect_equal(e$buffer_km, 50)
  expect_equal(e$type, "buffer")
  expect_equal(r2$init.args$buffer, 50)
  expect_equal(unname(as.vector(terra::ext(r2$rangeOutput))[1]), 20 - 50 / 111.32, tolerance = 0.01)
  expect_error(get_range(occ, eco, "ECO_NAME", buffer = -1, verbose = FALSE), "positive distance")
  expect_error(get_range(occ, eco, "ECO_NAME", buffer = "fill", verbose = FALSE), "positive distance")
})

test_that("cv_range() refits adaptive ranges with the stored arguments", {
  occ <- single_species_occ(species = "Crocuta crocuta", n = 15)
  eco <- two_ecoreg(occ)
  r <- get_range(occ, eco, "ECO_NAME", strategy = "strict", verbose = FALSE)
  called <- character(0)
  testthat::local_mocked_bindings(get_range = function(...) {
    a <- list(...); called <<- c(called, a$strategy)
    out <- getRange$new(); out$rangeOutput <- r$rangeOutput
    out
  }, .package = "gbif.range")
  cv <- suppressMessages(cv_range(r, verbose = FALSE))   # < 25 locations: jackknife
  expect_equal(attr(cv, "cv"), "jackknife")
  expect_true(length(called) > 1)
  expect_true(all(called == "strict"))
})

test_that("a layer with coast-clipped polygons attached: the range is cut to the sea", {
  # 'sea' ecoregion over x 0-20 (not clipped to the coast); land east of x = 15
  occ <- expand.grid(decimalLongitude = seq(10, 15.5, by = 0.5), decimalLatitude = 0:3)
  eco <- terra::as.polygons(terra::ext(0, 20, -10, 10), crs = "EPSG:4326")
  eco$PROVINC <- "sea"
  coast <- terra::as.polygons(terra::ext(0, 15, -10, 10), crs = "EPSG:4326")
  coast$PROVINC <- "sea"
  attr(eco, "coast_clipped") <- coast
  r <- get_range(occ, eco, "PROVINC", verbose = FALSE)
  expect_equal(r$diagnostics$outside, 0)                   # shore records kept
  expect_lte(as.vector(terra::ext(r$rangeOutput))[2], 15 + 1e-9)
  expect_gt(r$diagnostics$coast_cut_km2, 0)
  expect_equal(names(r$rangeOutput), c("PROVINC", "species"))
  # without the attached layer: not cut
  attr(eco, "coast_clipped") <- NULL
  r0 <- get_range(occ, eco, "PROVINC", verbose = FALSE)
  expect_gt(as.vector(terra::ext(r0$rangeOutput))[2], 15)
  expect_false("coast_cut_km2" %in% names(r0$diagnostics))
  # refits keep the cut
  attr(eco, "coast_clipped") <- coast
  r <- get_range(occ, eco, "PROVINC", verbose = FALSE)
  a <- gbif.range:::.refit_args(r)
  expect_s4_class(attr(a$ecoreg, "coast_clipped"), "SpatVector")
})

test_that("an eco_hd_marine-like layer without the coast-clipped polygons warns", {
  occ <- expand.grid(decimalLongitude = seq(10, 12, by = 0.5), decimalLatitude = 0:2)
  eco <- terra::as.polygons(terra::ext(0, 20, -10, 10), crs = "EPSG:4326")
  eco$PROVINC <- "sea"; eco$TYPE <- "PPOW"
  expect_warning(r <- get_range(occ, eco, "PROVINC", verbose = FALSE),
    "range not cut to the sea; use the layer returned by read_ecoreg\\('eco_hd_marine'\\)")
  expect_null(r$diagnostics$coast_cut_km2)
  attr(eco, "coast_clipped") <- eco
  expect_no_warning(get_range(occ, eco, "PROVINC", verbose = FALSE))
})

test_that("far clusters: small groups that shield each other are removed", {
  set.seed(7)
  eco <- terra::as.polygons(terra::ext(120, 175, -40, -10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  cloud <- function(n) data.frame(decimalLongitude = round(runif(n, 130, 143), 4),
    decimalLatitude = round(runif(n, -30, -20), 4))
  # main cloud (600 locations, extent ~1,500 km) plus two far groups of 2 and
  # 3 locations ~300 km apart, ~1,700 km from the cloud. Each group's nearest
  # other record is the other group (300 km < 0.16 c L), so the rule for
  # small groups alone keeps both; together they form one far cluster with
  # < 1% of the locations and < 10 cells.
  ga <- data.frame(decimalLongitude = c(160, 160.1), decimalLatitude = c(-25, -25.05))
  gb <- data.frame(decimalLongitude = c(160, 160.1, 160.05), decimalLatitude = c(-22.3, -22.3, -22.35))
  occ <- rbind(cloud(600), ga, gb)
  r <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  L <- r$diagnostics$extent_km
  expect_gt(0.16 * 1.6 * L, 300)                       # groups shield each other
  iso <- gbif.range:::.range_adaptive(occ, eco, "ECO_NAME")$isolated
  expect_true(all(paste(c(ga[, 1], gb[, 1]), c(ga[, 2], gb[, 2])) %in% iso))
  expect_equal(r$diagnostics$isolated, length(iso))
  expect_lt(as.vector(terra::ext(r$rangeOutput))[2], 150)
  # a far group covering 10 or more cells is kept (a population of its own)
  far10 <- data.frame(decimalLongitude = 160 + 0.5 * (0:9), decimalLatitude = -25)
  occ2 <- rbind(cloud(1100), far10)
  r2 <- get_range(occ2, eco, "ECO_NAME", verbose = FALSE)
  iso2 <- gbif.range:::.range_adaptive(occ2, eco, "ECO_NAME")$isolated
  expect_false(any(paste(far10[, 1], far10[, 2]) %in% iso2))
  expect_gt(as.vector(terra::ext(r2$rangeOutput))[2], 160)
})

test_that("records in an unnamed ecoregion polygon are kept, one ecoregion per polygon", {
  occ <- expand.grid(decimalLongitude = c(20:24, 31), decimalLatitude = 0:2)
  p <- function(x0, x1) terra::as.polygons(terra::ext(x0, x1, -10, 10), crs = "EPSG:4326")
  eco <- rbind(p(10, 22.5), p(22.5, 30), p(30, 40)); eco$ECO_NAME <- c("one", NA, "")
  expect_message(r <- get_range(occ, eco, "ECO_NAME"),
    "9 location\\(s\\) in ecoregion polygons without a name")
  expect_equal(r$diagnostics$outside, 0)
  expect_setequal(r$diagnostics$ecoregions$ecoregion, c("one", "unnamed_2", "unnamed_3"))
  cv <- suppressMessages(cv_range(r, nfolds = 2, verbose = FALSE))
  expect_s3_class(cv, "data.frame")
  # labels never clash with a real name, and refits use the same labels
  eco2 <- eco; eco2$ECO_NAME <- c("unnamed_2", NA, NA)
  r2 <- get_range(occ, eco2, "ECO_NAME", verbose = FALSE)
  expect_equal(anyDuplicated(r2$diagnostics$ecoregions$ecoregion), 0)
  expect_equal(nrow(r2$diagnostics$ecoregions), 3)
  expect_equal(gbif.range:::.eco_fix(eco, NULL, "ECO_NAME", FALSE)$eco$ECO_NAME,
    c("one", "unnamed_2", "unnamed_3"))
  # eco_hd_marine-like layers: the same rule
  m <- eco; m$PROVINC <- c("pa", "pb", "pc"); m$TYPE <- "x"
  expect_equal(gbif.range:::.eco_fix(m, NULL, "ECO_NAME", FALSE)$eco$ECO_NAME,
    c("one", "unnamed_2", "unnamed_3"))
  # named layers are unchanged
  eco3 <- eco; eco3$ECO_NAME <- c("one", "two", "three")
  expect_identical(gbif.range:::.eco_fix(eco3, NULL, "ECO_NAME", FALSE)$eco$ECO_NAME,
    eco3$ECO_NAME)
})

test_that("coordinates: text stops, invalid values are removed and counted", {
  occ <- expand.grid(decimalLongitude = 20:24, decimalLatitude = 0:2)
  eco <- terra::as.polygons(terra::ext(10, 40, -10, 10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  txt <- occ; txt$decimalLatitude <- as.character(txt$decimalLatitude)
  expect_error(get_range(txt, eco, "ECO_NAME", verbose = FALSE), "must be numeric")
  bad <- rbind(occ, data.frame(decimalLongitude = c(NA, 200, Inf, 21),
    decimalLatitude = c(1, 1, 1, -95)))
  expect_message(r <- get_range(bad, eco, "ECO_NAME"), "4 record\\(s\\) with missing")
  expect_equal(r$diagnostics$locations, 15)
  expect_equal(r$diagnostics$outside, 0)
  expect_error(get_range(bad[16:19, ], eco, "ECO_NAME", verbose = FALSE),
    "No record with valid coordinates")
})

test_that("ecoreg in another CRS or without CRS; res and elevation = FALSE", {
  occ <- expand.grid(decimalLongitude = 20:24, decimalLatitude = 0:2)
  eco <- terra::as.polygons(terra::ext(10, 40, -10, 10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  r <- get_range(occ, eco, "ECO_NAME", verbose = FALSE)
  expect_message(rp <- get_range(occ, terra::project(eco, "EPSG:3857"), "ECO_NAME"),
    "projected to longitude / latitude")
  expect_equal(terra::expanse(rp$rangeOutput), terra::expanse(r$rangeOutput),
    tolerance = 1e-3)
  en <- eco; terra::crs(en) <- ""
  expect_message(get_range(occ, en, "ECO_NAME"), "longitude / latitude \\(WGS84\\) assumed")
  ep <- terra::project(eco, "EPSG:3857"); terra::crs(ep) <- ""
  expect_error(get_range(occ, ep, "ECO_NAME", verbose = FALSE), "no coordinate system")
  for (v in list(-1, 0, 2, NA, c(0.1, 0.2))) {
    expect_error(get_range(occ, eco, "ECO_NAME", format = "SpatRaster", res = v,
      verbose = FALSE), "'res'")
  }
  r5 <- get_range(occ, eco, "ECO_NAME", elevation = FALSE, verbose = FALSE)
  expect_null(r5$init.args$elevation)
  expect_null(r5$diagnostics$elevation)
})

test_that("progress message: buffer / fill / whole, each ecoregion once", {
  occ <- expand.grid(decimalLongitude = 20:24, decimalLatitude = 0:2)
  eco <- terra::as.polygons(terra::ext(10, 40, -10, 10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  m <- testthat::capture_messages(get_range(occ, eco, "ECO_NAME"))
  m <- grep("occupied ecoregion", m, value = TRUE)
  expect_length(m, 1)
  expect_match(m, "^1 occupied ecoregion\\(s\\): (buffer|fill|whole) = 1\\s*$")
})

test_that("SpatRaster output is never empty, even for a range smaller than a cell", {
  isl <- terra::as.polygons(terra::ext(10.33, 10.37, 5.33, 5.37), crs = "EPSG:4326")
  isl$ECO_NAME <- "island"
  occ <- data.frame(decimalLongitude = 10.35, decimalLatitude = 5.35)
  for (rs in c(1, 0.5, 0.1)) {
    m <- testthat::capture_messages(expect_no_warning(r <- get_range(occ, isl,
      "ECO_NAME", format = "SpatRaster", res = rs)))
    # at 1 and 0.5 the island holds no cell centre; at 0.1 it holds one
    expect_equal(any(grepl("cells touched by the range are kept", m)), rs > 0.1)
    expect_equal(sum(!is.na(terra::values(r$rangeOutput))), 1)
  }
  # a range covering cell centres is unchanged (no fallback)
  big <- terra::as.polygons(terra::ext(10, 14, 4, 8), crs = "EPSG:4326")
  big$ECO_NAME <- "big"
  m <- testthat::capture_messages(get_range(occ, big, "ECO_NAME",
    format = "SpatRaster", res = 0.1))
  expect_false(any(grepl("cells touched", m)))
})

test_that("old call by position (1.9.2 arguments) stops with a clear message", {
  occ <- expand.grid(decimalLongitude = 20:24, decimalLatitude = 0:2)
  eco <- terra::as.polygons(terra::ext(10, 40, -10, 10), crs = "EPSG:4326")
  eco$ECO_NAME <- "one"
  expect_error(get_range(occ, eco, "ECO_NAME", 5, 4),
    "'strategy' \\(4th argument\\).*removed in 2.0.0")
})

test_that("a distance of 10,000 km or more takes the whole ecoregion (date line)", {
  # one ecoregion on both sides of the date line; its span (~21,000 km) is
  # larger than the distance, but terra::buffer() fails from ~10,000 km
  p1 <- terra::as.polygons(terra::ext(170, 180, -20, -10), crs = "EPSG:4326")
  p2 <- terra::as.polygons(terra::ext(-180, -170, -20, -10), crs = "EPSG:4326")
  eco <- terra::aggregate(rbind(p1, p2)); eco$ECO_NAME <- "dateline"
  occ <- data.frame(decimalLongitude = c(172, 175, 178, -178, -175, -172),
    decimalLatitude = c(-12, -15, -18, -12, -15, -18))
  expect_gt(gbif.range:::.ra_span(eco), 12000)
  expect_no_warning(r <- get_range(occ, eco, "ECO_NAME", buffer = 12000,
    verbose = FALSE))
  expect_equal(r$diagnostics$ecoregions$type, "whole")
  expect_equal(sum(terra::expanse(r$rangeOutput, unit = "km")),
    sum(terra::expanse(eco, unit = "km")), tolerance = 1e-6)
  # below 10,000 km the buffer is drawn as before
  r2 <- get_range(occ, eco, "ECO_NAME", buffer = 500, verbose = FALSE)
  expect_equal(r2$diagnostics$ecoregions$type, "buffer")
})
