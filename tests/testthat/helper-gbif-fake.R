# Offline fixtures for the 2.0 retrieval code: synthetic GBIF records, real
# Mapbox vector tiles built from them (GDAL MVT driver, as served by the GBIF
# maps API: 512 x 512 cells per tile, points at cell corners, attribute
# 'total', edge buffer), and a fake GBIF server (fake-gbif-server.R).

skip_if_no_fake_gbif <- function() {
	# the fake server runs in a background R process on a local port: not on CRAN
	testthat::skip_on_cran()
	testthat::skip_if_not_installed("httpuv")
	testthat::skip_if_not_installed("callr")
	testthat::skip_if_not_installed("protolite")
	d <- terra::gdal(drivers = TRUE)
	if (!any(d$name == "MVT" & grepl("write", d$can))) {
		testthat::skip("GDAL has no MVT writer")
	}
}

# Synthetic records: 'n' records (unique 4-decimal coordinates) spread over
# 'boxes' (list of c(xmin, xmax, ymin, ymax)), each with a share of the records
fake_records <- function(n, boxes, share = rep(1 / length(boxes), length(boxes)),
	seed = 1, absent = 0) {
	set.seed(seed)
	k <- as.vector(stats::rmultinom(1, n, share))
	xy <- do.call(rbind, lapply(seq_along(boxes), function(i) {
		b <- boxes[[i]]
		cbind(round(stats::runif(k[i] * 1.2, b[1], b[2]), 4),
			round(stats::runif(k[i] * 1.2, b[3], b[4]), 4))
	}))
	xy <- unique(xy)
	xy <- xy[xy[, 1] != xy[, 2] & abs(xy[, 1]) != abs(xy[, 2]), , drop = FALSE]
	# whole-number coordinates would fail the decimal (grain) filter
	xy <- xy[xy[, 1] %% 1 != 0 & xy[, 2] %% 1 != 0, , drop = FALSE]
	xy <- xy[sample(nrow(xy), n), , drop = FALSE]
	data.frame(
		key = 4000000000 + seq_len(n),               # > 2^31: must come back as character
		taxonKey = 1234,
		scientificName = "Fakus testus",
		acceptedTaxonKey = 1234,
		acceptedScientificName = "Fakus testus",
		decimalLongitude = xy[, 1],
		decimalLatitude = xy[, 2],
		basisOfRecord = rep(c("HUMAN_OBSERVATION", "PRESERVED_SPECIMEN"), length.out = n),
		occurrenceStatus = c(rep("ABSENT", absent), rep("PRESENT", n - absent)),
		year = rep(1980:2020, length.out = n),
		datasetKey = paste0("ds-", rep(1:7, length.out = n)),
		countryCode = "XX",
		stringsAsFactors = FALSE
	)
}

# Integer cell index of points at zoom z (floor: records)
fake_cell_index <- function(lon, lat, z) {
	npx <- 2^z * 512
	lat <- pmin(pmax(lat, -85.0511), 85.0511)
	r <- lat * pi / 180
	cbind(floor(((lon + 180) %% 360) / 360 * npx) %% npx,
		floor((1 - log(tan(r) + 1 / cos(r)) / pi) / 2 * npx))
}

# The true density map of 'records' at zoom z: one row per cell (px, py) with
# the record count and the lon / lat of the cell's top-left corner
fake_density_truth <- function(records, z) {
	ci <- fake_cell_index(records$decimalLongitude, records$decimalLatitude, z)
	ci <- ci[records$decimalLatitude <= 85.0511 & records$decimalLatitude >= -85.0511, , drop = FALSE]
	tb <- stats::aggregate(list(total = rep(1, nrow(ci))), list(px = ci[, 1], py = ci[, 2]), sum)
	npx <- 2^z * 512
	tb$lon <- tb$px / npx * 360 - 180
	tb$lat <- atan(sinh(pi * (1 - 2 * tb$py / npx))) * 180 / pi
	tb
}

# Real vector tiles of the density map at zooms 'zs', written with GDAL and
# stored uncompressed as <dir>/<taxonKey>/z/x/y.mvt
build_fake_tiles <- function(records, dir, taxon_keys = "1234", zs = 2:3) {
	for (z in zs) {
		tb <- fake_density_truth(records, z)
		v <- terra::vect(cbind(tb$lon, tb$lat), crs = "EPSG:4326",
			atts = data.frame(total = tb$total))
		tmp <- file.path(tempfile("mvt"))
		suppressWarnings(terra::writeVector(v, tmp, filetype = "MVT", layer = "occurrence",
			options = c(paste0("MINZOOM=", z), paste0("MAXZOOM=", z), "EXTENT=512",
				"BUFFER=64", "COMPRESS=NO", "FORMAT=DIRECTORY", "TILE_EXTENSION=pbf")))
		fs <- grep("pbf$", list.files(tmp, recursive = TRUE), value = TRUE)
		for (k in taxon_keys) for (f in fs) {
			b <- readBin(file.path(tmp, f), "raw", file.info(file.path(tmp, f))$size)
			if (length(b) > 1 && b[1] == as.raw(0x1f) && b[2] == as.raw(0x8b)) {
				b <- memDecompress(b, "gzip")
			}
			out <- file.path(dir, k, sub("pbf$", "mvt", f))
			dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
			writeBin(b, out)
		}
		unlink(tmp, recursive = TRUE)
	}
	invisible(dir)
}

# Starts the fake GBIF server on a free port; returns its base URL, a
# function to read its request log and a function to stop it.
start_fake_gbif <- function(records, tile_dir) {
	rds <- tempfile(fileext = ".rds")
	saveRDS(records, rds)
	port <- httpuv::randomPort()
	script <- testthat::test_path("fake-gbif-server.R")
	proc <- callr::r_bg(function(script, port, rds, tile_dir) {
		source(script)
		fake_gbif_serve(port, rds, tile_dir)
	}, args = list(script = normalizePath(script), port = port, rds = rds,
		tile_dir = normalizePath(tile_dir)))
	url <- paste0("http://127.0.0.1:", port)
	ok <- FALSE
	for (i in 1:100) {
		r <- tryCatch(curl::curl_fetch_memory(paste0(url, "/log")), error = function(e) NULL)
		if (!is.null(r) && r$status_code == 200) { ok <- TRUE; break }
		Sys.sleep(0.1)
	}
	if (!ok) {
		proc$kill()
		testthat::skip(paste("fake GBIF server did not start:", proc$read_all_error()))
	}
	list(url = url, proc = proc,
		log = function() {
			r <- curl::curl_fetch_memory(paste0(url, "/log"))
			unlist(jsonlite::fromJSON(rawToChar(r$content)))
		},
		stop = function() proc$kill())
}

# Fixture shared by the tests of one file: records, tiles and a running server
local_fake_gbif <- function(records, env = parent.frame()) {
	dir <- tempfile("tiles")
	build_fake_tiles(records, dir, taxon_keys = c("1234", "500"))
	srv <- start_fake_gbif(records, dir)
	withr::defer({ srv$stop(); unlink(dir, recursive = TRUE) }, envir = env)
	withr::local_options(list(gbif.range.api = srv$url), .local_envir = env)
	srv
}

# Mocks for name matching and counting (rgbif calls), used with
# testthat::local_mocked_bindings(.package = "gbif.range")
fake_counts_from <- function(records) {
	function(sp.key, has_xy, spatial_issue, wkt) {
		d <- records[records$occurrenceStatus == "PRESENT", ]
		if (!is.null(wkt)) {
			v <- as.numeric(regmatches(wkt, gregexpr("-?[0-9]+\\.?[0-9]*", wkt))[[1]])
			b <- c(min(v[c(TRUE, FALSE)]), max(v[c(TRUE, FALSE)]), min(v[c(FALSE, TRUE)]), max(v[c(FALSE, TRUE)]))
			d <- d[d$decimalLongitude >= b[1] & d$decimalLongitude <= b[2] &
				d$decimalLatitude >= b[3] & d$decimalLatitude <= b[4], ]
		}
		c(total = nrow(records), kept = nrow(d))
	}
}
