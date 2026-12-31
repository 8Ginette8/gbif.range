# Fake GBIF API for the offline tests, run in a background R process by
# start_fake_gbif() (helper-gbif-fake.R). It serves:
#   /v1/occurrence/search  records from an .rds table; honours taxonKey,
#                          geometry (box), occurrenceStatus, limit, offset,
#                          facet=datasetKey; taxonKey 429 answers "429" once per 'limit' value
#                          (Retry-After: 0); taxonKey 500 fails facet requests (HTTP 400)
#   /v2/map/occurrence/density/{z}/{x}/{y}.mvt
#                          real vector tiles from <tile_dir>/<taxonKey>/z/x/y.mvt,
#                          HTTP 204 when the tile does not exist
#   /log                   every request received so far (JSON)
fake_gbif_serve <- function(port, records_rds, tile_dir) {
	records <- readRDS(records_rds)
	log <- character(0)
	hits_429 <- character(0)  # 'limit' values already answered with 429

	parse_query <- function(qs) {
		qs <- sub("^\\?", "", qs)
		if (!nzchar(qs)) return(list())
		kv <- strsplit(strsplit(qs, "&", fixed = TRUE)[[1]], "=", fixed = TRUE)
		out <- list()
		for (p in kv) {
			k <- p[1]
			v <- if (length(p) > 1) utils::URLdecode(paste(p[-1], collapse = "=")) else ""
			out[[k]] <- c(out[[k]], v)
		}
		out
	}
	json <- function(x, status = 200L, headers = list()) {
		list(status = status,
			headers = c(list("Content-Type" = "application/json"), headers),
			body = as.character(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA,
				na = "null", null = "null")))
	}
	box_of <- function(wkt) {
		v <- as.numeric(regmatches(wkt, gregexpr("-?[0-9]+\\.?[0-9]*([eE][-+]?[0-9]+)?", wkt))[[1]])
		c(min(v[c(TRUE, FALSE)]), max(v[c(TRUE, FALSE)]), min(v[c(FALSE, TRUE)]), max(v[c(FALSE, TRUE)]))
	}

	app <- list(call = function(req) {
		path <- req$PATH_INFO
		q <- parse_query(req$QUERY_STRING)
		log <<- c(log, paste0(path, req$QUERY_STRING))

		if (identical(path, "/log")) return(json(as.list(log)))

		if (grepl("^/v2/map/occurrence/density/", path)) {
			zxy <- regmatches(path, regexpr("[0-9]+/[0-9]+/[0-9]+", path))
			f <- file.path(tile_dir, q$taxonKey[1], paste0(zxy, ".mvt"))
			# empty tile; the connection is closed because httpuv's empty 204
			# reply would corrupt the next response on a kept-alive connection
			if (!file.exists(f)) {
				return(list(status = 204L, headers = list(Connection = "close"), body = raw(0)))
			}
			return(list(status = 200L,
				headers = list("Content-Type" = "application/x-protobuf"),
				body = readBin(f, "raw", file.info(f)$size)))
		}

		if (identical(path, "/v1/occurrence/search")) {
			key <- q$taxonKey[1]
			lim <- if (is.null(q$limit)) "" else q$limit[1]
			if (identical(key, "429") && !lim %in% hits_429) {
				hits_429 <<- c(hits_429, lim)
				return(json(list(error = "too many"), status = 429L,
					headers = list("Retry-After" = "0")))
			}
			if (identical(key, "400")) return(json(list(error = "bad"), status = 400L))
			d <- records
			if (!is.null(q$geometry)) {
				b <- box_of(q$geometry[1])
				d <- d[d$decimalLongitude >= b[1] & d$decimalLongitude <= b[2] &
					d$decimalLatitude >= b[3] & d$decimalLatitude <= b[4], , drop = FALSE]
			}
			if (!is.null(q$occurrenceStatus)) {
				d <- d[d$occurrenceStatus %in% q$occurrenceStatus, , drop = FALSE]
			}
			if (!is.null(q$basisOfRecord)) d <- d[d$basisOfRecord %in% q$basisOfRecord, , drop = FALSE]
			if (!is.null(q$year)) {
				y <- as.numeric(strsplit(q$year[1], ",")[[1]])
				d <- d[d$year >= min(y) & d$year <= max(y), , drop = FALSE]
			}
			if (identical(q$facet[1], "datasetKey")) {
				# taxonKey 500: the facet request fails (400: no retries needed in the test)
				if (identical(key, "500")) return(json(list(error = "facet down"), status = 400L))
				tb <- table(d$datasetKey)
				return(json(list(offset = 0, limit = 0, endOfRecords = TRUE, count = nrow(d),
					results = list(),
					facets = list(list(field = "DATASET_KEY",
						counts = lapply(names(tb), function(k) list(name = k, count = as.numeric(tb[[k]])))))
				)))
			}
			off <- as.numeric(if (is.null(q$offset)) 0 else q$offset[1])
			lim <- as.numeric(if (is.null(q$limit)) 20 else q$limit[1])
			idx <- seq_len(nrow(d))
			idx <- idx[idx > off & idx <= off + lim]
			return(json(list(offset = off, limit = lim,
				endOfRecords = off + length(idx) >= nrow(d), count = nrow(d),
				results = d[idx, , drop = FALSE])))
		}
		list(status = 404L, headers = list(), body = "not found")
	})
	httpuv::runServer("127.0.0.1", port, app)
}
