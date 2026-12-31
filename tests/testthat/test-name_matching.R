# Name matching (get_status(), get_gbif(), get_gbif_count()), offline with
# mocked rgbif::name_backbone() / name_usage()

bb_row <- function(key = 1, name = "Salix alba", status = "ACCEPTED",
  family = "Salicaceae", accepted = NA, speciesKey = key) {
  data.frame(usageKey = key, scientificName = name, canonicalName = name,
    status = status, matchType = "EXACT", confidence = 99, rank = "SPECIES",
    family = family, familyKey = nchar(family), speciesKey = speciesKey,
    acceptedUsageKey = accepted, stringsAsFactors = FALSE)
}

usage_mock <- function(all_name = "Salix alba L.", iucn = data.frame(category = "LC"),
  related = NULL, seen = NULL) {
  function(key, data = "all", limit = 100, ...) {
    if (!is.null(seen)) assign("limit", limit, envir = seen)
    warning("name_usage() works by default with the out-of-date GBIF Backbone ",
      "Taxonomy. Consider using rcol::col_usage() instead.")
    out <- switch(data,
      all = data.frame(key = key, scientificName = all_name,
        canonicalName = "Salix alba", rank = "SPECIES", genus = "Salix",
        family = "Salicaceae", order = "Malpighiales", class = "Magnoliopsida",
        phylum = "Tracheophyta"),
      synonyms = data.frame(key = 99, scientificName = "Salix vitellina L.",
        canonicalName = "Salix vitellina", rank = "SPECIES"),
      children = data.frame(),
      iucnRedListCategory = iucn,
      related = related)
    list(data = out)
  }
}

test_that("get_status(): names keep their letters x; no backbone warning; limit 1000", {
  seen <- new.env()
  testthat::local_mocked_bindings(
    name_backbone = function(...) bb_row(name = "Salix alba"),
    name_usage = usage_mock(seen = seen), .package = "rgbif")
  expect_no_warning(s <- get_status("Salix alba", verbose = FALSE))
  expect_equal(seen$limit, 1000)
  expect_equal(s$scientificName[1], "Salix alba L.")       # not "Sali\u00D7alba"
  expect_false(any(grepl("\u00D7", s$scientificName)))
  expect_equal(s$sp_nameMatch[1], "INPUT")
  expect_equal(s$IUCN_status[1], "LC")
})

test_that("get_status(): empty IUCN answer and no related names", {
  testthat::local_mocked_bindings(
    name_backbone = function(...) bb_row(),
    name_usage = usage_mock(iucn = data.frame(category = character(0)),
      related = data.frame()), .package = "rgbif")
  s <- suppressWarnings(get_status("Salix alba", level = "all", verbose = FALSE))
  expect_true(all(s$IUCN_status == "NOT_FOUND"))
  expect_false("RELATED" %in% s$gbif_status)
  expect_true("ACCEPTED" %in% s$gbif_status)
})

test_that("get_status(): an IUCN answer without a category column gives no warning", {
  skip_if_not_installed("tibble")
  testthat::local_mocked_bindings(
    name_backbone = function(...) bb_row(),
    name_usage = usage_mock(iucn = tibble::tibble(), related = data.frame()),
    .package = "rgbif")
  w <- character(0)
  s <- withCallingHandlers(get_status("Salix alba", level = "all", verbose = FALSE),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("category", w)))
  expect_true(all(s$IUCN_status == "NOT_FOUND"))
})

test_that("same name in two families: the accepted one, in get_status() and get_gbif()", {
  two <- rbind(bb_row(key = 10, family = "Asteraceae"),
    bb_row(key = 20, status = "SYNONYM", family = "Fabaceae", accepted = 30,
      speciesKey = 30))
  testthat::local_mocked_bindings(name_backbone = function(...) two,
    name_usage = usage_mock(), .package = "rgbif")
  expect_message(k <- gbif.range:::.gbif_match_taxon("Salix alba"),
    "matches names in several families \\(Asteraceae, Fabaceae\\): the accepted one is used \\(Asteraceae\\)")
  expect_equal(k, 10)
  expect_message(s <- get_status("Salix alba"), "several families")
  expect_equal(s$gbif_key[1], 10)
})

test_that("no connection during name matching: message and empty output", {
  testthat::local_mocked_bindings(
    name_backbone = function(...) stop("Could not resolve host: api.gbif.org"),
    .package = "rgbif")
  expect_message(s <- get_status("Salix alba"), "GBIF name request failed for 'Salix alba'")
  expect_true(is.na(s$gbif_key))
  expect_message(g <- get_gbif("Salix alba"), "GBIF name matching failed for 'Salix alba' \\(Could not resolve host")
  expect_equal(nrow(g), 0)
  expect_error(get_gbif("Salix alba", error_skip = FALSE), "GBIF name matching failed")
  expect_message(n <- get_gbif_count("Salix alba"), "GBIF name matching failed")
  expect_null(n)
  # a failure in a later name_usage() request also gives the empty output
  testthat::local_mocked_bindings(name_backbone = function(...) bb_row(),
    name_usage = function(...) stop("timeout"), .package = "rgbif")
  expect_message(s2 <- get_status("Salix alba"), "request failed .*timeout")
  expect_true(is.na(s2$gbif_key))
})

test_that("only rgbif's out-of-date Backbone warning is muffled", {
  testthat::local_mocked_bindings(name_usage = function(...) {
    warning("name_usage() works by default with the out-of-date GBIF Backbone Taxonomy.")
    warning("something else")
    list(data = NULL)
  }, .package = "rgbif")
  w <- testthat::capture_warnings(gbif.range:::.gbif_name_usage(1, "all"))
  expect_equal(w, "something else")
})

test_that("one species name at a time", {
  for (f in list(get_status, get_gbif, get_gbif_count)) {
    expect_error(f(c("Salix alba", "Salix caprea")), "Give one species name at a time")
  }
})

# The real GBIF answer for "Salix alba" (strict, Dec 2026): first row NONE,
# then two accepted species in two families and two synonyms
salix_answer <- function() {
  tibble::tibble(
    usageKey = c(NA, 7882712, 5372513, 8042646, 8397355),
    scientificName = c(NA, "Salix alba (Crawford, 1914) Crawford, 1914",
      "Salix alba L.", "Salix alba Kern.", "Salix alba Thunb."),
    canonicalName = c(NA, rep("Salix alba", 4)),
    rank = c(NA, rep("SPECIES", 4)),
    status = c(NA, "ACCEPTED", "ACCEPTED", "SYNONYM", "SYNONYM"),
    matchType = c("NONE", rep("EXACT", 4)),
    confidence = c(NA, 117, 117, 116, 116),
    family = c(NA, "Polycitoridae", "Salicaceae", "Salicaceae", "Salicaceae"),
    speciesKey = c(NA, 7882712, 5372513, 5582592, 7104103),
    acceptedUsageKey = c(NA, NA, NA, 5582592, 7104103))
}

test_that("ambiguous name (first row NONE): family chooses, in all three functions", {
  skip_if_not_installed("tibble")
  seen <- new.env()
  testthat::local_mocked_bindings(name_backbone = function(...) salix_answer(),
    name_usage = usage_mock(), .package = "rgbif")
  testthat::local_mocked_bindings(.gbif_counts = function(sp.key, ...) {
    assign("key", sp.key, envir = seen); c(total = 5, kept = 0) },
    .package = "gbif.range")
  # without family: empty, one message
  m <- testthat::capture_messages(k <- gbif.range:::.gbif_match_taxon("Salix alba"))
  expect_null(k)
  expect_length(m, 1)
  expect_match(m, "'Salix alba' is an accepted name in several families \\(Polycitoridae, Salicaceae\\)\\. Give 'family'")
  m <- testthat::capture_messages(s <- get_status("Salix alba"))
  expect_true(is.na(s$gbif_key[1]))
  expect_equal(sum(grepl("accepted name in several families", m)), 1)
  expect_false(any(grepl("No synonyms distinction", m)))
  expect_null(suppressMessages(get_gbif_count("Salix alba")))
  expect_equal(nrow(suppressMessages(get_gbif("Salix alba"))), 0)
  # with family = "Salicaceae": Salix alba L.
  expect_equal(gbif.range:::.gbif_match_taxon("Salix alba", family = "Salicaceae",
    verbose = FALSE), 5372513)
  s <- get_status("Salix alba", family = "Salicaceae", verbose = FALSE)
  expect_equal(s$gbif_key[1], 5372513)
  seen$key <- NULL
  suppressMessages(get_gbif_count("Salix alba", family = "Salicaceae", verbose = FALSE))
  expect_equal(seen$key, 5372513)
  seen$key <- NULL
  suppressMessages(get_gbif("Salix alba", family = "Salicaceae", verbose = FALSE))
  expect_equal(seen$key, 5372513)
})

test_that("several accepted species in the same family: names listed, empty output", {
  skip_if_not_installed("tibble")
  a <- salix_answer(); a$family[2] <- "Salicaceae"
  testthat::local_mocked_bindings(name_backbone = function(...) a,
    name_usage = usage_mock(), .package = "rgbif")
  m <- testthat::capture_messages(k <- gbif.range:::.gbif_match_taxon("Salix alba"))
  expect_null(k)
  expect_length(m, 1)
  expect_match(m, "GBIF has several accepted species named 'Salix alba' in Salicaceae \\(Salix alba \\(Crawford, 1914\\) Crawford, 1914; Salix alba L\\.\\): no choice could be made")
  # only synonyms of different species left: the message of before
  b <- salix_answer()[c(1, 4, 5), ]
  testthat::local_mocked_bindings(name_backbone = function(...) b, .package = "rgbif")
  expect_message(k <- gbif.range:::.gbif_match_taxon("Salix alba"), "No synonyms distinction")
  expect_null(k)
})
