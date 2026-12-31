# get_doi() offline: no request is ever sent here (derived datasets need a
# GBIF account and are not tested).

test_that("one derived-dataset DOI for all methods; one download is linked", {
  sent <- list()
  testthat::local_mocked_bindings(
    derived_dataset = function(...) {
      sent[[length(sent) + 1]] <<- list(...)
      list(doi = "10.15468/dd.fake")
    },
    .package = "rgbif"
  )
  a <- getGBIF(data.frame(datasetKey = "ds-1", decimalLongitude = 1, decimalLatitude = 2))
  attr(a, "download_doi") <- "10.15468/dl.aaaaaa"
  attr(a, "download_key") <- "0000001-000000000000001"
  b <- a
  attr(b, "download_doi") <- "10.15468/dl.bbbbbb"
  s <- getGBIF(data.frame(datasetKey = "ds-2", decimalLongitude = 1, decimalLatitude = 2))
  g <- getGBIF(data.frame(input_search = "x", decimalLongitude = 1, decimalLatitude = 1, n = 9))
  attr(g, "datasets") <- data.frame(datasetKey = "ds-3", count = 9)
  dd <- function(x) get_doi(x, title = "t", description = "d")
  # a download alone: a derived dataset too, linked to its download DOI
  expect_equal(dd(a)$doi, "10.15468/dd.fake")
  expect_equal(sent[[1]]$gbif_download_doi, "10.15468/dl.aaaaaa")
  expect_equal(sent[[1]]$citation_data$datasetKey, "ds-1")
  # one download mixed with search and grid: one DOI, linked to the download
  dd(list(a, s, g))
  expect_equal(sent[[2]]$gbif_download_doi, "10.15468/dl.aaaaaa")
  expect_setequal(sent[[2]]$citation_data$datasetKey, c("ds-1", "ds-2", "ds-3"))
  # several downloads: one DOI, no link, every dataset credited
  dd(list(a, b))
  expect_null(sent[[3]]$gbif_download_doi)
  expect_equal(sent[[3]]$citation_data$count, 2)
  expect_equal(sent[[3]]$description,
    "d. Based on GBIF downloads 10.15468/dl.aaaaaa, 10.15468/dl.bbbbbb.")
  # no download: no link, description untouched
  dd(list(s, g))
  expect_null(sent[[4]]$gbif_download_doi)
  expect_equal(sent[[4]]$description, "d")
  # one download: description untouched; a final period is not doubled
  expect_equal(sent[[1]]$description, "d")
  get_doi(list(a, b, s), title = "t", description = "My data.")
  expect_equal(sent[[5]]$description,
    "My data. Based on GBIF downloads 10.15468/dl.aaaaaa, 10.15468/dl.bbbbbb.")
})

test_that("citation table: grid datasets and search records are summed by dataset", {
  s <- getGBIF(data.frame(datasetKey = c("ds-1", "ds-1", "ds-2", NA),
    decimalLongitude = 1:4, decimalLatitude = 1:4))
  g <- getGBIF(data.frame(input_search = "x", decimalLongitude = 1, decimalLatitude = 1, n = 9))
  attr(g, "datasets") <- data.frame(datasetKey = c("ds-2", "ds-3"), count = c(4, 5))
  tb <- gbif.range:::.gbif_citation_table(list(s, g))
  tb <- tb[order(tb$datasetKey), ]
  expect_equal(tb$datasetKey, c("ds-1", "ds-2", "ds-3"))
  expect_equal(tb$count, c(2, 5, 5))
  # a grid output alone (no datasetKey column) is cited from its attribute
  expect_equal(sum(gbif.range:::.gbif_citation_table(list(g))$count), 9)
})

test_that("inputs without dataset information are flagged", {
  x <- getGBIF(data.frame(decimalLongitude = 1, decimalLatitude = 2))
  expect_warning(tb <- gbif.range:::.gbif_citation_table(list(x)), "not cited")
  expect_equal(nrow(tb), 0)
  expect_error(suppressWarnings(get_doi(x, title = "t", description = "d")),
    "No contributing datasets")
})
