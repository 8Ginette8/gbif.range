# get_gbif() 2.0 retrieval against a fake GBIF server (no internet):
# real vector tiles for the density maps, an occurrence search that honours
# box geometries, paging and facets. Name matching and counts are mocked.

skip_if_no_fake_gbif()

# 25,200 records: dense Europe (> 10k in one window), South America, both
# sides of the antimeridian, a strip beyond the map's 85.05 deg limit; the
# first 300 are absences
REC <- fake_records(25200, boxes = list(
	c(0, 20, 40, 55), c(-70, -50, -20, 0), c(175, 179.99, -20, -10),
	c(-179.99, -175, -20, -10), c(-10, 10, 85.2, 86)),
	share = c(14000, 8000, 1500, 1500, 200) / 25200, absent = 300)
SRV <- local_fake_gbif(REC, env = testthat::teardown_env())
PRESENT <- REC[REC$occurrenceStatus == "PRESENT", ]
FIELDS <- sort(c("taxonKey", "scientificName", "acceptedTaxonKey",
	"acceptedScientificName", "individualCount", "occurrenceStatus",
	"establishmentMeans", "degreeOfEstablishment", "decimalLatitude",
	"decimalLongitude", "basisOfRecord", "coordinateUncertaintyInMeters",
	"countryCode", "country", "year", "datasetKey", "institutionCode",
	"publishingOrgKey", "taxonomicStatus", "taxonRank"))
xykey <- function(d) paste(d$decimalLongitude, d$decimalLatitude)
mock_gbif <- function(key = 1234, env = parent.frame()) {
	testthat::local_mocked_bindings(
		.gbif_match_taxon = function(...) key,
		.gbif_counts = fake_counts_from(REC),
		.package = "gbif.range", .env = env
	)
}

test_that("density map: real tiles decode to every cell and count, copies removed", {
	for (z in 2:3) {
		got <- gbif.range:::.gbif_density_cells(1234, c(-180, 180, -90, 90), z = z)
		truth <- fake_density_truth(REC, z)
		ci <- gbif.range:::.gbif_cell_xy(got$lon, got$lat, z, corner = TRUE)
		g <- data.frame(px = ci[, 1], py = ci[, 2], n = got$n)
		m <- merge(truth, g, by = c("px", "py"), all = TRUE)
		expect_equal(nrow(got), nrow(truth))           # no edge-buffer copies left
		expect_false(anyNA(m$total)); expect_false(anyNA(m$n))
		expect_equal(m$n, m$total)
	}
	# regional extent: only the tiles under the box are requested
	a <- gbif.range:::.gbif_tile_xy(0, 55, 3)
	b <- gbif.range:::.gbif_tile_xy(20, 40, 3)
	n_tiles <- (b[["x"]] - a[["x"]] + 1) * (b[["y"]] - a[["y"]] + 1)
	n0 <- length(SRV$log())
	got <- gbif.range:::.gbif_density_cells(1234, c(0, 20, 40, 55), z = 3)
	expect_equal(sum(grepl("density", SRV$log()[-(1:n0)])), n_tiles)
	expect_lt(n_tiles, 64)
})

test_that("density map: empty tiles (HTTP 204) give no cells", {
	got <- gbif.range:::.gbif_density_cells(9999, c(-180, 180, -90, 90), z = 2)
	expect_equal(nrow(got), 0)
})

test_that("cell de-duplication handles antimeridian copies", {
	z <- 3
	# two cells, each with a copy on the other side of the antimeridian
	# (lon >= 180 and lon < -180), as the edge buffer of tiles x = 0 / x = 7 gives
	m <- rbind(c(-179.9, -15, 5), c(-179.9 + 360, -15, 5),
		c(179.95, -15, 2), c(179.95 - 360, -15, 2))
	d <- gbif.range:::.gbif_dedup_cells(m, z)
	expect_equal(nrow(d), 2)
	expect_equal(sort(d$n), c(2, 5))
	expect_true(all(d$lon >= -180 & d$lon < 180))
})

test_that("search windows cover every record and add the polar strips", {
	w <- gbif.range:::.gbif_windows_from_tiles(1234, terra::ext(-180, 180, -90, 90),
		verbose = FALSE)
	boxes <- t(vapply(w, gbif.range:::.gbif_wkt_box, numeric(4)))
	inside <- vapply(seq_len(nrow(PRESENT)), function(i) {
		any(PRESENT$decimalLongitude[i] >= boxes[, 1] & PRESENT$decimalLongitude[i] <= boxes[, 2] &
			PRESENT$decimalLatitude[i] >= boxes[, 3] & PRESENT$decimalLatitude[i] <= boxes[, 4])
	}, logical(1))
	expect_true(all(inside))
	expect_true(any(abs(boxes[, 3] - 85.0511) < 1e-9 & boxes[, 4] == 90))
	expect_true(any(boxes[, 3] == -90 & abs(boxes[, 4] + 85.0511) < 1e-9))
	expect_gt(length(w), 9)   # the 3 x 3 start grid was split in dense areas
})

test_that("a window above 10,000 records is split on its exact count", {
	eu <- gbif.range:::.gbif_box_wkt(c(0, 20, 40, 55))
	n_eu <- sum(PRESENT$decimalLongitude >= 0 & PRESENT$decimalLongitude <= 20 &
		PRESENT$decimalLatitude >= 40 & PRESENT$decimalLatitude <= 55)
	expect_gt(n_eu, 10000)
	d <- gbif.range:::.gbif_search_window(1234, TRUE, FALSE, eu, 10000, c(FIELDS, "key"))
	expect_setequal(unique(d$key), format(PRESENT$key[PRESENT$decimalLongitude >= 0 &
		PRESENT$decimalLongitude <= 20 & PRESENT$decimalLatitude >= 40 &
		PRESENT$decimalLatitude <= 55], scientific = FALSE, trim = TRUE))
	# no geometry: 3 x 3 split of the world, every record fetched
	d <- gbif.range:::.gbif_search_window(1234, TRUE, FALSE, NULL, 10000, c(FIELDS, "key"))
	expect_equal(length(unique(d$key)), nrow(PRESENT))
	expect_type(d$key, "character")
	expect_false(any(grepl("e\\+", d$key)))
})

test_that("get_gbif(method = 'search'): all records, same with 1 or 2 in flight", {
	mock_gbif()
	keep <- PRESENT[PRESENT$basisOfRecord == "HUMAN_OBSERVATION", ]
	x2 <- get_gbif("Fakus testus", method = "search", centroids = TRUE, verbose = FALSE)
	expect_equal(attr(x2, "method"), "search")
	expect_setequal(xykey(x2), xykey(keep))          # incl. the polar strip
	expect_equal(nrow(x2), nrow(keep))               # window-edge copies removed
	withr::local_options(gbif.range.connections = 1)
	x1 <- get_gbif("Fakus testus", method = "search", centroids = TRUE, verbose = FALSE)
	expect_setequal(xykey(x1), xykey(x2))
})

test_that("search sends occurrenceStatus=PRESENT unless absences = TRUE", {
	mock_gbif()
	geo <- terra::ext(-70, -50, -20, 0)
	n0 <- length(SRV$log())
	a <- get_gbif("Fakus testus", geo = geo, method = "search", absences = TRUE,
		centroids = TRUE, verbose = FALSE)
	req <- SRV$log()[-(1:n0)]
	expect_false(any(grepl("occurrenceStatus", req)))
	expect_true(any(a$occurrenceStatus == "ABSENT"))
	n0 <- length(SRV$log())
	p <- get_gbif("Fakus testus", geo = geo, method = "search", centroids = TRUE, verbose = FALSE)
	req <- SRV$log()[-(1:n0)]
	expect_true(all(grepl("occurrenceStatus=PRESENT", req[grepl("occurrence/search", req)])))
	expect_false(any(p$occurrenceStatus == "ABSENT"))
})

test_that("get_gbif(method = 'grid'): every cell and count, centres in their cells", {
	mock_gbif()
	g <- get_gbif("Fakus testus", method = "grid", verbose = FALSE)
	truth <- fake_density_truth(REC, 3)
	expect_equal(attr(g, "method"), "grid")
	expect_equal(nrow(g), nrow(truth))
	expect_equal(sum(g$n), sum(truth$total))
	ci <- fake_cell_index(g$decimalLongitude, g$decimalLatitude, 3)   # floor of the centre
	m <- merge(truth, data.frame(px = ci[, 1], py = ci[, 2], n = g$n), by = c("px", "py"))
	expect_equal(nrow(m), nrow(truth))
	expect_equal(m$n, m$total)
	expect_true(all(g$input_search == "Fakus testus"))
})

test_that("grid: geo box, basis and year reach GBIF; datasets for get_doi()", {
	mock_gbif()
	b <- c("HUMAN_OBSERVATION", "OBSERVATION")
	n0 <- length(SRV$log())
	g <- get_gbif("Fakus testus", method = "grid", geo = terra::ext(0, 10, 40, 50),
		basis = b, time_period = c(1990, 2010), verbose = FALSE)
	req <- SRV$log()[-(1:n0)]
	tiles <- req[grepl("density", req)]
	facet <- req[grepl("facet=datasetKey", req)]
	expect_true(all(grepl("basisOfRecord=HUMAN_OBSERVATION&basisOfRecord=OBSERVATION", tiles)))
	expect_true(all(grepl("year=1990,2010", tiles)))
	expect_length(facet, 1)
	expect_true(grepl("geometry=", facet) && grepl("year=1990,2010", facet) &&
		grepl("basisOfRecord=HUMAN_OBSERVATION", facet) && grepl("facetLimit=100000", facet))
	# cells clipped to the box
	expect_true(all(g$decimalLongitude >= 0 & g$decimalLongitude <= 10 &
		g$decimalLatitude >= 40 & g$decimalLatitude <= 50))
	# contributing datasets = what the facet counts for the same filters
	sel <- PRESENT[PRESENT$basisOfRecord %in% b & PRESENT$year >= 1990 & PRESENT$year <= 2010 &
		PRESENT$decimalLongitude >= 0 & PRESENT$decimalLongitude <= 10 &
		PRESENT$decimalLatitude >= 40 & PRESENT$decimalLatitude <= 50, ]
	ds <- attr(g, "datasets")
	tb <- table(sel$datasetKey)
	expect_setequal(ds$datasetKey, names(tb))
	expect_equal(ds$count[match(names(tb), ds$datasetKey)], as.numeric(tb))
})

test_that("grid: a failing dataset facet gives a warning, not a silent gap", {
	mock_gbif(key = 500)
	expect_warning(g <- get_gbif("Fakus testus", method = "grid", verbose = FALSE),
		"contributing datasets")
	expect_gt(nrow(g), 0)
	expect_equal(nrow(attr(g, "datasets")), 0)
})

test_that("HTTP: 429 is retried after Retry-After; other client errors stop at once", {
	u <- paste0(SRV$url, "/v1/occurrence/search?taxonKey=429&limit=1")
	expect_message(j <- gbif.range:::.gbif_get_json(u, ntries = 3), "429")
	expect_equal(j$count, nrow(REC))
	# quiet (get_gbif(verbose = FALSE)): retried without the message
	withr::local_options(gbif.range.quiet = TRUE)
	u2 <- paste0(SRV$url, "/v1/occurrence/search?taxonKey=429&limit=2")
	expect_no_message(j <- gbif.range:::.gbif_get_json(u2, ntries = 3))
	expect_equal(j$count, nrow(REC))
	withr::local_options(gbif.range.quiet = NULL)
	t0 <- Sys.time()
	e <- tryCatch(gbif.range:::.gbif_get_json(paste0(SRV$url, "/v1/occurrence/search?taxonKey=400"),
		ntries = 5), error = function(e) e)
	expect_s3_class(e, "gbif_request_error")
	expect_equal(e$cause, "HTTP 400"); expect_equal(e$attempts, 1)
	expect_match(conditionMessage(e), "HTTP 400")
	expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
})

test_that("requests carry the package User-Agent", {
	expect_match(gbif.range:::.gbif_ua(), "^gbif.range/.*github.com/8Ginette8/gbif.range")
})
