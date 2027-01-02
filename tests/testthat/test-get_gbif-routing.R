# Routing of get_gbif(method = "auto" / explicit) without network access:
# name matching, counts and the three retrieval methods are mocked, so each
# case checks only which method is chosen, the 80k search cap, the GBIF
# account check and error_skip.

fake_out_cols <- c("acceptedScientificName", "acceptedTaxonKey", "basisOfRecord",
	"coordinateUncertaintyInMeters", "country", "countryCode", "datasetKey",
	"decimalLatitude", "decimalLongitude", "degreeOfEstablishment",
	"establishmentMeans", "individualCount", "institutionCode",
	"occurrenceStatus", "publishingOrgKey", "scientificName", "taxonKey",
	"taxonRank", "taxonomicStatus", "year")

fake_rec_df <- function() {
	d <- as.data.frame(setNames(rep(list(NA), length(fake_out_cols)), fake_out_cols))
	d <- d[rep(1, 3), ]
	d$decimalLongitude <- c(10.1234, 11.2345, 12.3456)
	d$decimalLatitude <- c(45.1234, 46.2345, 47.3456)
	d$basisOfRecord <- "HUMAN_OBSERVATION"
	d$occurrenceStatus <- "PRESENT"
	d$datasetKey <- "ds-1"
	d
}

# Runs get_gbif() with 'n' records counted; returns the chosen method (or the
# condition) and how often each retrieval helper was called
route <- function(n, ..., creds = FALSE, verbose = FALSE) {
	called <- character(0)
	testthat::local_mocked_bindings(
		.gbif_match_taxon = function(...) 1234,
		.gbif_counts = function(...) c(total = n, kept = n),
		.gbif_search = function(...) { called <<- c(called, "search"); fake_rec_df() },
		.gbif_grid = function(sp.key, sp_name, ...) {
			called <<- c(called, "grid")
			g <- data.frame(input_search = sp_name, decimalLongitude = 1.5,
				decimalLatitude = 2.5, n = 3)
			attr(g, "datasets") <- data.frame(datasetKey = "ds-1", count = 3)
			g
		},
		.gbif_download = function(...) {
			called <<- c(called, "download")
			list(data = fake_rec_df(), key = "0000001-000000000000001", doi = "10.15468/dl.fake01")
		},
		.package = "gbif.range"
	)
	# never real credentials: fake values or none at all
	if (creds) {
		withr::local_envvar(GBIF_USER = "u", GBIF_PWD = "p", GBIF_EMAIL = "e@x.org")
	} else {
		withr::local_envvar(GBIF_USER = "", GBIF_PWD = "", GBIF_EMAIL = "")
	}
	res <- tryCatch(get_gbif("Fakus testus", verbose = verbose, ...),
		error = function(e) e)
	list(res = res, called = called)
}

method_of <- function(r) if (inherits(r$res, "error")) "error" else attr(r$res, "method")

test_that("auto: coarse grain uses search up to 10,000 records, grid above", {
	# grid needs protolite (a suggested package): assume it is installed
	testthat::local_mocked_bindings(.gbif_has_protolite = function() TRUE,
		.package = "gbif.range")
	r <- route(10000, grain = 100)
	expect_equal(method_of(r), "search"); expect_equal(r$called, "search")
	r <- route(10001, grain = 100)
	expect_equal(method_of(r), "grid"); expect_equal(r$called, "grid")
	expect_true("n" %in% names(r$res))
	expect_equal(attr(r$res, "datasets")$count, 3)
})

test_that("auto: the coarse rule starts at grain = 10 km", {
	# grid needs protolite (a suggested package): assume it is installed
	testthat::local_mocked_bindings(.gbif_has_protolite = function() TRUE,
		.package = "gbif.range")
	expect_equal(method_of(route(10001, grain = 10)), "grid")
	expect_equal(method_of(route(10001, grain = 9.99)), "search")
})

test_that("auto: fine grain uses search up to 80,000 records, download above", {
	r <- route(80000, grain = 1)
	expect_equal(method_of(r), "search")
	r <- route(80001, grain = 1, creds = TRUE)
	expect_equal(method_of(r), "download"); expect_equal(r$called, "download")
	expect_equal(attr(r$res, "download_doi"), "10.15468/dl.fake01")
	expect_equal(attr(r$res, "download_key"), "0000001-000000000000001")
})

test_that("download without a GBIF account stops before any request", {
	# error_skip = TRUE: empty result with a message naming both ways out
	expect_message(r <- route(80001, grain = 1, error_skip = TRUE, verbose = TRUE),
		"credentials are missing.*method = 'grid'")
	expect_s3_class(r$res, "getGBIF")
	expect_equal(nrow(r$res), 0)
	expect_length(r$called, 0)
	# error_skip = FALSE: error
	r <- route(80001, grain = 1, error_skip = FALSE)
	expect_s3_class(r$res, "error")
	expect_match(conditionMessage(r$res), "GBIF credentials are missing")
	expect_length(r$called, 0)
	# explicit method = "download" behaves the same
	r <- route(5, method = "download", error_skip = FALSE)
	expect_s3_class(r$res, "error")
})

test_that("explicit search is capped at 80,000 records", {
	r <- route(80000, method = "search")
	expect_equal(method_of(r), "search")
	r <- route(80001, method = "search", error_skip = TRUE)
	expect_equal(nrow(r$res), 0); expect_length(r$called, 0)
	r <- route(80001, method = "search", error_skip = FALSE)
	expect_match(conditionMessage(r$res), "More than 80,000 records")
})

test_that("explicit grid and download are used whatever the count", {
	expect_equal(method_of(route(5, method = "grid")), "grid")
	expect_equal(method_of(route(5, method = "download", creds = TRUE)), "download")
})

test_that("removed and deprecated arguments", {
	r <- route(5, occ_samp = 1000)
	expect_match(conditionMessage(r$res), "'occ_samp' was removed in gbif.range 2.0.0")
	r <- route(5, should_use_occ_download = TRUE, creds = TRUE)
	expect_match(conditionMessage(r$res), "'should_use_occ_download' was removed in gbif.range 2.0.0")
	expect_match(conditionMessage(r$res), "method = 'download'")
	r <- route(5, should_use_occ_download = FALSE)
	expect_match(conditionMessage(r$res), "'should_use_occ_download' was removed")
})

test_that("grid warns once about record-level filters that cannot apply", {
	expect_warning(route(5, method = "grid", duplicates = TRUE, centroids = FALSE),
		"ignored: duplicates")
	expect_no_warning(route(5, method = "grid"))
})

test_that("no records: empty output, no retrieval", {
	r <- route(0)
	expect_equal(nrow(r$res), 0); expect_length(r$called, 0)
})

test_that("get_gbif_count() reports the same numbers as get_gbif()", {
	testthat::local_mocked_bindings(
		.gbif_match_taxon = function(...) 1234,
		.gbif_counts = function(...) c(total = 50, kept = 42),
		.package = "gbif.range"
	)
	expect_equal(get_gbif_count("Fakus testus", verbose = FALSE), c(50, 42))
})

test_that("fallback window discovery keeps every valid window (1.9.2 line-701 fix)", {
  # round with a failed split (NULL, NULL) before a successful one: 1.9.2
  # dropped the good windows of the second box
  m <- list(list(NULL, NULL), list(list("W1", "W2"), list(c(0, 1, 0, 1))))
  r <- gbif.range:::.gbif_merge_split(m)
  expect_equal(r$good, list("W1", "W2"))
  expect_equal(r$bad, list(c(0, 1, 0, 1)))
})

test_that("fallback window discovery survives a failed tile count", {
  # first top-level tile holds 15,000 records (split again), the others none;
  # in the split, the first micro-tile count fails (1.9.2: vapply() error that
  # stopped the whole retrieval), the others hold 100 records each
  geo <- terra::ext(0, 10, 0, 10)
  n_top <- length(gbif.range::make_tiles(geo, ntiles = 10, sext = TRUE)[[1]])
  calls <- 0
  local_mocked_bindings(.gbif_occ_count = function(...) {
    calls <<- calls + 1
    if (calls == 1) return(15000)
    if (calls <= n_top) return(0)
    if (calls == n_top + 1) stop("polygon too small")
    100
  }, .package = "gbif.range")
  w <- expect_no_error(gbif.range:::.gbif_windows_occcount(1, geo, TRUE, FALSE))
  n_micro <- calls - n_top
  expect_gt(n_micro, 1)
  expect_length(w, n_micro - 1)          # every micro tile except the failed one
  expect_true(all(grepl("^POLYGON", unlist(w))))
})

`%||%` <- function(a, b) if (is.null(a)) b else a

test_that("download: establishment is filtered by GBIF (selected values or no value)", {
  p <- gbif.range:::.gbif_download_preds(1234, list(wkt = NULL), TRUE, FALSE,
    c("native", "naturalized"))
  est <- p[[length(p)]]
  expect_equal(as.character(attr(est, "type")), "or")
  expect_equal(as.character(est[[1]]$type), "in")
  expect_equal(as.character(est[[1]]$key), "DEGREE_OF_ESTABLISHMENT")
  expect_equal(est[[1]]$values, c("native", "naturalized"))
  expect_equal(as.character(est[[2]]$type), "isNull")
  expect_equal(as.character(est[[2]]$parameter), "DEGREE_OF_ESTABLISHMENT")
  # no geometry predicate for a worldwide query; one with a box
  types <- function(p) vapply(p, function(x) as.character(x$type %||% attr(x, "type")), "")
  expect_false("within" %in% types(p))
  p2 <- gbif.range:::.gbif_download_preds(1234, list(wkt = "POLYGON((0 0,1 0,1 1,0 1,0 0))"),
    TRUE, FALSE, "native")
  expect_true("within" %in% types(p2))
})

test_that("download: get_gbif() passes 'establishment' to the request", {
  got <- NULL
  testthat::local_mocked_bindings(
    .gbif_match_taxon = function(...) 1234,
    .gbif_counts = function(...) c(total = 5, kept = 5),
    .gbif_download = function(sp.key, geo, has_xy, spatial_issue, establishment, ...) {
      got <<- establishment
      list(data = fake_rec_df(), key = "k", doi = "d")
    },
    .package = "gbif.range"
  )
  withr::local_envvar(GBIF_USER = "u", GBIF_PWD = "p", GBIF_EMAIL = "e@x.org")
  get_gbif("Fakus testus", method = "download", establishment = c("native", "captive"),
    verbose = FALSE)
  expect_equal(got, c("native", "captive"))
  get_gbif("Fakus testus", method = "download", verbose = FALSE)
  expect_equal(got, eval(formals(get_gbif)$establishment))
})

test_that("establishment: 'spreading' and 'naturalized' are allowed and kept by default", {
  def <- eval(formals(get_gbif)$establishment)
  expect_true(all(c("spreading", "naturalized") %in% def))
  expect_false(any(duplicated(def)))
  # the grid warning compares against the same default
  expect_no_warning(gbif.range:::.gbif_grid_warn(list(has_xy = TRUE,
    spatial_issue = FALSE, duplicates = FALSE, absences = FALSE, establishment = def,
    add_infos = NULL, identic_xy = FALSE, wConverted_xy = TRUE, centroids = FALSE)))
  expect_equal(method_of(route(5, establishment = c("spreading", "managed"))), "search")
  expect_s3_class(route(5, establishment = "zoo")$res, "error")
})

test_that("auto without protolite: search instead of grid up to 80,000 records", {
	testthat::local_mocked_bindings(.gbif_has_protolite = function() FALSE,
		.package = "gbif.range")
	# coarse grain, above the grid threshold: search, with a message even when quiet
	expect_message(r <- route(10001, grain = 100), "'protolite' package is not installed")
	expect_equal(method_of(r), "search"); expect_equal(r$called, "search")
	expect_message(r <- route(80000, grain = 100), "using search instead of grid")
	expect_equal(method_of(r), "search")
	# above the search limit of auto: grid, which asks for protolite
	r <- route(80001, grain = 100)
	expect_equal(r$called, "grid")
	# unchanged: below the threshold, at fine grain, and with protolite
	expect_no_message(r <- route(10000, grain = 100))
	expect_equal(method_of(r), "search")
	expect_equal(method_of(route(80001, grain = 1, creds = TRUE)), "download")
})

test_that("auto with protolite still uses grid above 10,000 records", {
	testthat::local_mocked_bindings(.gbif_has_protolite = function() TRUE,
		.package = "gbif.range")
	expect_no_message(r <- route(10001, grain = 100))
	expect_equal(method_of(r), "grid")
})

test_that("empty outputs carry the method once it is known", {
	r <- route(0, method = "search")
	expect_equal(nrow(r$res), 0); expect_equal(attr(r$res, "method"), "search")
	r <- route(80001, grain = 1, error_skip = TRUE)  # auto -> download, no account
	expect_equal(nrow(r$res), 0); expect_equal(attr(r$res, "method"), "download")
	r <- route(0)  # auto, nothing counted: no method chosen
	expect_null(attr(r$res, "method"))
})

test_that("map tiles use ntries", {
	got <- NULL
	testthat::local_mocked_bindings(
		.gbif_fetch_raw = function(urls, conn = 3, ntries = 10, progress = FALSE) {
			got <<- ntries
			rep(list(raw(0)), length(urls))
		},
		.package = "gbif.range"
	)
	gbif.range:::.gbif_density_cells(1, c(0, 10, 40, 50), z = 2, ntries = 4)
	expect_equal(got, 4)
})

test_that("a failed GBIF request gives one short warning, or an error", {
	fail_search <- function(...) {
		stop(gbif.range:::.gbif_request_error(10, "HTTP 503",
			"https://api.gbif.org/v1/occurrence/search?taxonKey=1234&limit=300"))
	}
	testthat::local_mocked_bindings(
		.gbif_match_taxon = function(...) 1234,
		.gbif_counts = function(...) c(total = 50, kept = 50),
		.gbif_search = fail_search,
		.package = "gbif.range"
	)
	txt <- paste0("GBIF search failed for 'Fakus testus' (taxonKey 1234) after 10 ",
		"attempt(s) (HTTP 503). No records returned. Try again later, or raise 'ntries'.")
	# error_skip = TRUE: a warning even with verbose = FALSE, no URL, empty output
	expect_warning(res <- get_gbif("Fakus testus", verbose = FALSE), txt, fixed = TRUE)
	expect_equal(nrow(res), 0)
	expect_equal(attr(res, "method"), "search")
	w <- tryCatch(get_gbif("Fakus testus", verbose = FALSE), warning = function(w) w)
	expect_false(grepl("https://", conditionMessage(w)))
	# error_skip = FALSE: an error with the same text
	expect_error(get_gbif("Fakus testus", verbose = FALSE, error_skip = FALSE), txt,
		fixed = TRUE)
	# another error (e.g. from rgbif during a download): its message, no attempts
	testthat::local_mocked_bindings(
		.gbif_download = function(...) stop("Service unavailable"),
		.package = "gbif.range"
	)
	withr::local_envvar(GBIF_USER = "u", GBIF_PWD = "p", GBIF_EMAIL = "e@x.org")
	expect_warning(get_gbif("Fakus testus", method = "download", verbose = FALSE),
		"GBIF download failed for 'Fakus testus' (taxonKey 1234): Service unavailable.",
		fixed = TRUE)
})

test_that("grid without protolite keeps its install message", {
	testthat::local_mocked_bindings(
		.gbif_match_taxon = function(...) 1234,
		.gbif_counts = function(...) c(total = 50, kept = 50),
		.gbif_has_protolite = function() FALSE,
		.package = "gbif.range"
	)
	expect_message(res <- get_gbif("Fakus testus", method = "grid"), "install.packages\\('protolite'\\)")
	expect_equal(nrow(res), 0)
})

test_that("has_xy not TRUE: auto never grids, search is not split by area", {
	# auto: search up to 80,000 records and download above, at any grain
	expect_equal(method_of(route(20000, grain = 100, has_xy = FALSE)), "search")
	expect_equal(method_of(route(20000, grain = 100, has_xy = NULL)), "search")
	expect_equal(method_of(route(80001, grain = 100, has_xy = FALSE, creds = TRUE)),
		"download")
	# search: one query paged up to the cap, no window discovery
	got <- NULL
	testthat::local_mocked_bindings(
		.gbif_windows_from_tiles = function(...) stop("no windows expected"),
		.gbif_windows_occcount = function(...) stop("no windows expected"),
		.gbif_fetch_parallel = function(windows, sp.key, has_xy, spatial_issue,
			limit_total, ...) {
			got <<- list(windows = windows, limit = limit_total)
			list(NULL)
		},
		.package = "gbif.range"
	)
	geo <- gbif.range:::.gbif_geo(NULL)
	gbif.range:::.gbif_search(1234, geo, 20000, FALSE, FALSE, "year", 3, FALSE, FALSE)
	expect_equal(got$windows, list(NULL))
	expect_equal(got$limit, 80000)
})

test_that("an empty output prints one line with the reason, not its columns", {
	r <- suppressMessages(route(80001, grain = 1, error_skip = TRUE, verbose = TRUE))
	out <- utils::capture.output(print(r$res))
	expect_length(out, 1)
	expect_match(out, "^getGBIF: no records\\. This query needs a GBIF download.*credentials are missing")
	# the object itself is unchanged: 0 rows, the usual columns and class
	expect_equal(nrow(r$res), 0)
	expect_true(all(c("decimalLongitude", "decimalLatitude", "year") %in% names(r$res)))
	expect_s3_class(r$res, c("getGBIF", "data.frame"))
	# no reason stored: still one line
	expect_identical(utils::capture.output(print(getGBIF(data.frame(a = numeric(0))))),
		"getGBIF: no records")
	# with records: the usual data.frame print
	g <- getGBIF(data.frame(a = 1:2))
	expect_identical(utils::capture.output(print(g)),
		utils::capture.output(print(as.data.frame(g))))
})

test_that("a misspelled argument stops and names it; cd_round() arguments pass", {
	expect_error(get_gbif("Fakus testus", occ_donwload_user = "u"),
		"Unknown argument in get_gbif\\(\\): 'occ_donwload_user' \\(did you mean 'occ_download_user'\\?\\)")
	expect_error(get_gbif("Fakus testus", foo = 1, bar = 2), "Unknown arguments.*'foo'.*'bar'")
	expect_error(gbif.range:::.gbif_check_dots(c("T1", "")), "must be named")
	expect_null(gbif.range:::.gbif_check_dots(c("T1", "reg_out_thresh", "value")))
	expect_null(gbif.range:::.gbif_check_dots(NULL))
})
