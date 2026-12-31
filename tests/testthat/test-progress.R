# Progress line "running \ 45%": display only, interactive + verbose

grab <- function(expr) {
  msgs <- character(0)
  val <- withCallingHandlers(expr, message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = val, text = paste(msgs, collapse = ""))
}

test_that("off when not interactive, and never with verbose = FALSE", {
  withr::local_options(gbif.range.progress = NULL)
  skip_if(interactive())
  expect_false(gbif.range:::.progress_on(TRUE))
  withr::local_options(gbif.range.progress = TRUE)
  expect_false(gbif.range:::.progress_on(FALSE))
  expect_true(gbif.range:::.progress_on(TRUE))
})

test_that("forced on: one line, true share, wiped at the end", {
  withr::local_options(gbif.range.progress = TRUE)
  g <- grab({
    expect_true(gbif.range:::.progress_start("t", 4))
    gbif.range:::.progress_tick("t", 2)
    gbif.range:::.progress_end("t")
  })
  expect_match(g$text, "^\rrunning [|/\\\\-] 50%")
  expect_false(grepl("\n", g$text, fixed = TRUE))
  expect_match(g$text, "\r {16}\r$")
  expect_null(gbif.range:::.pg$who)
})

test_that("no total yet: nothing drawn; shares never pass 100%", {
  withr::local_options(gbif.range.progress = TRUE)
  g <- grab({
    gbif.range:::.progress_start("t", NA_real_)
    gbif.range:::.progress_tick("t", 5)
    gbif.range:::.progress_end("t")
  })
  expect_identical(g$text, "")
  g <- grab({
    gbif.range:::.progress_start("t", 2)
    gbif.range:::.progress_tick("t", 9)
    gbif.range:::.progress_end("t")
  })
  expect_match(g$text, "100%")
})

test_that("one bar at a time: nested calls show nothing", {
  withr::local_options(gbif.range.progress = TRUE)
  withr::defer(gbif.range:::.progress_end("outer"))
  invisible(grab(gbif.range:::.progress_start("outer", 10)))
  expect_false(gbif.range:::.progress_start("inner", 3))
  gbif.range:::.progress_tick("inner", 3)
  expect_equal(gbif.range:::.pg$done, 0)
})

test_that("a message printed meanwhile wipes the line first", {
  withr::local_options(gbif.range.progress = TRUE)
  g <- grab({
    gbif.range:::.progress_start("t", 2)
    gbif.range:::.progress_tick("t")
    gbif.range:::.progress_message("hello")
    gbif.range:::.progress_end("t")
  })
  expect_match(g$text, "50%\r {16}\rhello\n$")
})

test_that("an error wipes the line and frees the bar", {
  withr::local_options(gbif.range.progress = TRUE)
  f <- function() {
    if (gbif.range:::.progress_start("f", 2)) on.exit(gbif.range:::.progress_end("f"))
    gbif.range:::.progress_tick("f")
    stop("boom")
  }
  g <- grab(try(f(), silent = TRUE))
  expect_match(g$text, "\r {16}\r$")
  expect_null(gbif.range:::.pg$who)
})

test_that("get_range(), cv_range(), robustness_range(): same results, bar wiped", {
  occ <- expand.grid(decimalLongitude = seq(20, by = 0.7, length.out = 6),
    decimalLatitude = seq(0, by = 0.7, length.out = 5))
  occ$input_search <- "Fakus testus"
  eco <- rbind(terra::as.polygons(terra::ext(10, 23, -10, 10), crs = "EPSG:4326"),
    terra::as.polygons(terra::ext(23, 40, -10, 10), crs = "EPSG:4326"))
  eco$ECO_NAME <- c("west", "east")

  withr::local_options(gbif.range.progress = FALSE)
  r0 <- suppressMessages(get_range(occ, eco, "ECO_NAME", format = "SpatRaster"))
  cv0 <- suppressMessages(cv_range(r0, seed = 1))
  rb0 <- suppressMessages(robustness_range(r0, seed = 1))

  withr::local_options(gbif.range.progress = TRUE)
  g1 <- grab(get_range(occ, eco, "ECO_NAME", format = "SpatRaster"))
  expect_match(g1$text, "running [|/\\\\-] [0-9]+%")
  expect_match(g1$text, "\r {16}\r30 locations")
  expect_identical(terra::values(g1$value$rangeOutput), terra::values(r0$rangeOutput))

  g2 <- grab(cv_range(r0, seed = 1))
  expect_identical(g2$value, cv0)
  expect_false(grepl("...fold", g2$text, fixed = TRUE))
  expect_match(g2$text, "running .*\r {16}\r")
  expect_null(gbif.range:::.pg$who)

  g3 <- grab(robustness_range(r0, seed = 1))
  expect_identical(terra::values(g3$value$frequency), terra::values(rb0$frequency))
  expect_identical(g3$value$index, rb0$index)
  expect_false(grepl("...map", g3$text, fixed = TRUE))
  # the refits (get_range() inside) draw nothing of their own: one bar of 5 maps
  expect_match(g3$text, "running . (20|40|60|80|100)%")
  expect_false(grepl("running . (33|50|66|67)%", g3$text))
})

test_that("get_gbif() search: the share follows the records received", {
  withr::local_options(gbif.range.progress = TRUE)
  page <- list(count = 4, endOfRecords = FALSE,
    results = data.frame(key = 1:2, decimalLongitude = 1, decimalLatitude = 1))
  local_mocked_bindings(.gbif_get_json = function(url, ntries = 10) page,
    .package = "gbif.range")
  g <- grab({
    gbif.range:::.progress_start("get_gbif", 4)
    d <- gbif.range:::.gbif_search_window(1, TRUE, FALSE, NULL, 4,
      c("key", "decimalLongitude", "decimalLatitude"))
    done <- gbif.range:::.pg$done
    gbif.range:::.progress_end("get_gbif")
    done
  })
  expect_equal(g$value, 4)
  expect_match(g$text, "^\rrunning . 50%")
})

test_that(".coast_cut(): same cut as one intersect(), line on or off, wiped", {
  # the cut as it was done before 2.0.0 final (one intersect of the whole range)
  old_cut <- function(range, coast) {
    box <- terra::as.polygons(terra::ext(range), crs = terra::crs(coast))
    cl <- coast[rowSums(terra::relate(coast, box, "intersects")) > 0, 1]
    cl <- gbif.range:::.ra_repair(cl)
    terra::values(cl) <- NULL
    f <- names(range)[1]
    x <- terra::intersect(range[, f], cl)
    x <- terra::aggregate(x, by = f)[, f]
    x <- x[order(match(x[[f]][[1]], range[[f]][[1]]))]
    for (v in setdiff(names(range), f)) {
      x[[v]] <- range[[v]][[1]][match(x[[f]][[1]], range[[f]][[1]])]
    }
    x
  }
  sq <- function(x0, x1, y0, y1) terra::as.polygons(terra::ext(x0, x1, y0, y1),
    crs = "EPSG:4326")
  # three ecoregions; "c" lies on land only (dropped by the cut)
  range <- rbind(sq(0, 10, 0, 10), sq(10, 20, 0, 10), sq(30, 40, 0, 10))
  range$ECO <- c("a", "b", "c"); range$species <- "x"
  # sea polygons: two squares and a self-intersecting (invalid) bow tie
  bow <- terra::vect("POLYGON ((2 2, 8 8, 8 2, 2 8, 2 2))", crs = "EPSG:4326")
  coast <- rbind(sq(0, 5, 0, 10), sq(12, 18, 2, 6), bow)
  coast$ECO <- c("s1", "s2", "s3")
  expect_false(all(terra::is.valid(coast)))

  ref <- old_cut(range, coast)
  withr::local_options(gbif.range.progress = FALSE)
  off <- gbif.range:::.coast_cut(range, coast, verbose = TRUE)
  withr::local_options(gbif.range.progress = TRUE)
  g <- grab(gbif.range:::.coast_cut(range, coast, verbose = TRUE))
  on <- g$value

  for (x in list(off$range, on$range)) {
    expect_identical(x$ECO, c("a", "b"))
    expect_identical(x$species, c("x", "x"))
    expect_equal(terra::expanse(x), terra::expanse(ref), tolerance = 1e-10)
  }
  expect_identical(terra::geom(on$range), terra::geom(off$range))
  expect_equal(on$removed_km2, off$removed_km2)
  expect_match(g$text, "^Cutting the range to the sea...\n\rrunning ")
  expect_match(g$text, "\r {16}\r$")
  expect_null(gbif.range:::.pg$who)
})
