### =========================================================================
### Internal helpers for get_gbif() (2.0.0 retrieval)
### =========================================================================
# Ported from the development code used for the 2026 evaluation panel
# (get_gbif_dev(), 2026-11-09 / facetLimit 100000 since 2026-11-12).
# Nothing here is exported.
#
# Hidden option, for offline tests only:
#   options(gbif.range.api = "http://127.0.0.1:<port>")  # base URL of the GBIF API
#   options(gbif.range.connections = 1)                  # search pages in flight (default 2)

# Records per search window: a window above this is split (GBIF deep paging is slow)
.GBIF_WINDOW_MAX <- 10000
# Cap of method = "search", to keep it reasonably fast; same as the
# fine-grain limit of auto (decided 17 Dec 2026, was 100,000)
.GBIF_SEARCH_CAP <- 80000
# auto rule: grain >= 10 km -> search up to 10k, grid above;
#            grain <  10 km -> search up to 80k, download above
.GBIF_AUTO_COARSE <- 10000
.GBIF_AUTO_FINE <- 80000
# Zoom of the density map used for grid outputs (~10 km cells) and for search windows (~20 km)
.GBIF_GRID_Z <- 3
.GBIF_WINDOW_Z <- 2
.GBIF_LAT_MAX <- 85.0511

.gbif_api <- function() getOption("gbif.range.api", "https://api.gbif.org")

.gbif_ua <- function() {
	v <- tryCatch(as.character(utils::packageVersion("gbif.range")), error = function(e) "dev")
	paste0("gbif.range/", v, " (https://github.com/8Ginette8/gbif.range)")
}

.gbif_handle <- function() {
	curl::new_handle(useragent = .gbif_ua(), connecttimeout = 30, timeout = 120)
}

.gbif_fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

# protolite (Suggests) decodes the density maps used by grid and by the search windows
.gbif_has_protolite <- function() requireNamespace("protolite", quietly = TRUE)

# get_gbif(): arguments in '...' go to CoordinateCleaner::cd_round(). Any other
# name (e.g. a misspelled argument) stops, with the closest get_gbif()
# argument when there is one.
.GBIF_CD_ROUND_ARGS <- c("T1", "reg_out_thresh", "reg_dist_min", "reg_dist_max",
	"min_unique_ds_size", "test", "value")
.gbif_check_dots <- function(dots) {
	if (!length(dots)) return(invisible(NULL))
	if (any(is.null(dots)) || any(!nzchar(dots))) {
		stop("Arguments in '...' of get_gbif() must be named (they go to ",
			"CoordinateCleaner::cd_round()).", call. = FALSE)
	}
	# cd_round() arguments that get_gbif() sets itself are not in the list
	f <- tryCatch(names(formals(CoordinateCleaner::cd_round)), error = function(e) NULL)
	ok <- union(.GBIF_CD_ROUND_ARGS,
		setdiff(f, c("...", "x", "lon", "lat", "ds", "graphs", "verbose")))
	bad <- setdiff(dots, ok)
	if (!length(bad)) return(invisible(NULL))
	own <- names(formals(get_gbif))
	hint <- vapply(bad, function(b) {
		m <- own[utils::adist(b, own)[1, ] <= 2]
		if (length(m)) paste0(" (did you mean '", m[1], "'?)") else ""
	}, character(1))
	stop("Unknown argument", if (length(bad) > 1) "s", " in get_gbif(): ",
		paste0("'", bad, "'", hint, collapse = ", "), ". Other arguments in '...' ",
		"go to CoordinateCleaner::cd_round(): ", paste(ok, collapse = ", "), ".",
		call. = FALSE)
}


#############################################################
### Name matching and counts (shared with get_gbif_count())
#############################################################

# Resolves 'sp_name' against the GBIF Backbone (pinned: rgbif >= 3.9 defaults
# to Catalogue of Life) and returns the matched Backbone row, or NULL (with a
# message) when no usable match is found. Shared by get_gbif(),
# get_gbif_count() (through .gbif_match_taxon()) and get_status(), so the
# three choose the same name. A failed request (e.g. no connection) raises a
# 'gbif_name_error'. warn_infra: warn when only infraspecific matches exist.
.gbif_match_backbone <- function(sp_name, search = TRUE, rank = NULL, phylum = NULL,
	class = NULL, order = NULL, family = NULL, conf_match = 80, verbose = TRUE,
	warn_infra = FALSE) {

	if (!search) {
		# Search input name via fuzzy match and direct search
		bsearch <- .gbif_backbone(
			sp_name,
			rank = rank,
			phylum = phylum,
			class = class,
			order = order,
			family = family,
			verbose = FALSE,
			strict = FALSE,
			checklistKey = GBIF_BACKBONE_KEY
		)

	} else {
		# Search input name via strict match and refined search
		bsearch <- .gbif_backbone(
			sp_name,
			verbose = TRUE,
			strict = TRUE,
			checklistKey = GBIF_BACKBONE_KEY
		)

		q.crit <- !vapply(
			list(rank, phylum, class, order, family),
			is.null,
			logical(1)
		)

		# Filter by the supplied criteria if results are available
		# FIX 2.0.0 (also in 1.9.2): for an ambiguous name GBIF's first row is
		# matchType "NONE" and the candidates follow, so test every row
		if (any(!bsearch$matchType %in% "NONE")) {
			if (any(q.crit)) {
				id.crit <- c("rank", "phylum", "class", "order", "family")[q.crit]
				p.crit <- unlist(list(rank, phylum, class, order, family)[q.crit])
				n.test <- id.crit %in% names(bsearch)

				if (any(n.test)) {
					# Selecting which
					id.crit2 <- id.crit[n.test]
					p.crit2 <- p.crit[n.test]

					# Apply the requested criteria
					for (i in seq_along(id.crit2)) {
						bsearch <- bsearch[c(bsearch[, id.crit2[i]])[[1]] %in% p.crit2[i], ]

						if (nrow(bsearch) == 0) {
							bsearch <- data.frame(matchType = "NONE")
						}
					}
				}

				if (!all(n.test)) {
					pp <- paste(id.crit[!n.test], collapse = ", ")
					warning(
						"'", pp,
						"' level(s) not available in GBIF, could not be employed...\n"
					)
				}
			}
		}

		# Continue with or without the supplied criteria
		if (nrow(bsearch) > 1) {
			if (all(!bsearch$rank %in% c("SPECIES", "SUBSPECIES", "VARIETY"))) {
				if (isTRUE(verbose)) message("Not match found...")
				return(NULL)

			} else {
				s.keep <- bsearch[bsearch$rank %in%
					c("SPECIES", "SUBSPECIES", "VARIETY"), ]
				s.keep <- s.keep[s.keep$status %in% c("ACCEPTED", "SYNONYM"), ]
				if (nrow(s.keep) == 0) {
					if (isTRUE(verbose)) message("Not match found...")
					return(NULL)

				} else if (nrow(s.keep) > 1) {
					# If only subspecies and variety are found, prioritize one
					if (all(s.keep$rank %in% c("VARIETY", "SUBSPECIES"))) {
						if (warn_infra) {
							warning("Only subspecies and variety matches found. ",
								"Consider using rank = 'SUBSPECIES' or rank = 'VARIETY' to ",
								"prioritize one of them.")
						}
						if ("var." %in% strsplit(sp_name, " ")[[1]]) {
							bsearch <- s.keep[s.keep$rank %in% "VARIETY", ]
							if (nrow(bsearch) == 0) {
								bsearch <- s.keep[s.keep$rank %in% "SUBSPECIES", ]
							}

						} else {
							bsearch <- s.keep[s.keep$rank %in% "SUBSPECIES", ]
						}

					} else {
						bsearch <- s.keep[s.keep$rank %in% "SPECIES", ]
					}

					# An accepted name among the matches is kept, also when the
					# matches lie in different families (with a message)
					if (any(bsearch$status %in% "ACCEPTED")) {
						famof <- function(x) if ("family" %in% names(x)) {
							unique(stats::na.omit(as.character(x$family)))
						} else character(0)
						fam <- famof(bsearch)
						acc <- bsearch[bsearch$status %in% "ACCEPTED", ]
						acc.sp <- if ("speciesKey" %in% names(acc)) {
							!duplicated(acc$speciesKey)
						} else rep(TRUE, nrow(acc))
						acc <- acc[acc.sp, ]
						if (nrow(acc) > 1) {
							# several accepted species with this name: no choice made
							fa <- famof(acc)
							if (isTRUE(verbose)) {
								if (length(fa) > 1) {
									message("'", sp_name, "' is an accepted name in several ",
										"families (", paste(fa, collapse = ", "), "). Give ",
										"'family' (or phylum / class / order) to choose.")
								} else {
									message("GBIF has several accepted species named '",
										sp_name, "'", if (length(fa)) paste0(" in ", fa), " (",
										paste(acc$scientificName, collapse = "; "),
										"): no choice could be made.")
								}
							}
							return(NULL)
						}
						bsearch <- acc
						if (length(fam) > 1 && isTRUE(verbose)) {
							message("'", sp_name, "' matches names in several families (",
								paste(fam, collapse = ", "), "): the accepted one is used",
								if (length(famof(acc))) paste0(" (", famof(acc)[1], ")"),
								". Give 'family' (or phylum / class / order) to choose.")
						}
					}

				} else {
					bsearch <- s.keep
				}

				# If not the same species overall return empty
				s.usp <- length(unique(bsearch$speciesKey)) == 1
				if (!s.usp) {
					if (isTRUE(verbose)) {
						message(
							"No synonyms distinction could be made. Consider using phylum/class/order/family..."
						)
					}
					return(NULL)

				} else {
					bsearch <- bsearch[1, ]
				}
			}
		}
	}

	if (bsearch$matchType %in% "NONE") {
		if (isTRUE(verbose)) message("No species name found...")
		return(NULL)
	}

	if (bsearch$confidence[1] < conf_match) {
		if (isTRUE(verbose)) message("Confidence match not high enough...")
		return(NULL)
	}

	bsearch
}

# Accepted taxon key of 'sp_name' as a number, or NULL (see
# .gbif_match_backbone())
.gbif_match_taxon <- function(sp_name, ...) {
	bsearch <- .gbif_match_backbone(sp_name, ...)
	if (is.null(bsearch)) return(NULL)
	# Get the accepted key (numeric: rgbif >= 3.9 reads a character key as a COL key)
	sp.key <- if (bsearch$status %in% "SYNONYM") bsearch$acceptedUsageKey else bsearch$usageKey
	if (grepl("^[0-9]+$", sp.key)) sp.key <- as.numeric(sp.key)
	sp.key
}

# rgbif::name_backbone() / name_usage(); a failed request (e.g. no
# connection) raises a 'gbif_name_error'. name_usage(): only rgbif 3.9.0's
# "out-of-date GBIF Backbone" warning is muffled, and limit = 1000 (the
# default 100 cut long synonym / children lists).
.gbif_name_error <- function(e) {
	stop(structure(class = c("gbif_name_error", "error", "condition"),
		list(message = conditionMessage(e), call = NULL)))
}
.gbif_backbone <- function(...) {
	tryCatch(rgbif::name_backbone(...), error = .gbif_name_error)
}
.gbif_name_usage <- function(key, data) {
	tryCatch(withCallingHandlers(
		rgbif::name_usage(key, data = data, limit = 1000),
		warning = function(w) {
			if (grepl("out-of-date GBIF Backbone", conditionMessage(w))) {
				invokeRestart("muffleWarning")
			}
		}), error = .gbif_name_error)
}

# Study area: the bounding box of 'geo' for every method (as in 1.9.2; a
# polygon is not clipped). Returns the extent and its WKT (NULL = world).
.gbif_geo <- function(geo) {
	if (is.null(geo)) return(list(ext = terra::ext(), wkt = NULL, is_global = TRUE))
	if (inherits(geo, c("sf", "Spatial"))) geo <- terra::vect(geo)
	if (inherits(geo, "SpatVector")) {
		cr <- terra::crs(geo)
		if (nzchar(cr) && !terra::is.lonlat(geo)) geo <- terra::project(geo, "EPSG:4326")
	}
	if (!inherits(geo, "SpatExtent")) geo <- terra::ext(geo)
	wkt <- paste0(
		"POLYGON((", geo$xmin, " ", geo$ymin, ", ",
			geo$xmax, " ", geo$ymin, ", ",
			geo$xmax, " ", geo$ymax, ", ",
			geo$xmin, " ", geo$ymax, ", ",
			geo$xmin, " ", geo$ymin, "))"
	)
	list(ext = geo, wkt = wkt, is_global = FALSE)
}

# Total records and records kept by the query filters (within the 'geo' box)
.gbif_counts <- function(sp.key, has_xy, spatial_issue, wkt) {
	total <- .gbif_occ_count(
		taxonKey = sp.key,
		hasCoordinate = NULL,
		hasGeospatialIssue = NULL,
		geometry = NULL
	)
	kept <- .gbif_occ_count(
		taxonKey = sp.key,
		hasCoordinate = has_xy,
		hasGeospatialIssue = spatial_issue,
		geometry = wkt
	)
	c(total = total, kept = kept)
}

# rgbif::occ_count() with a numeric (Backbone) taxon key: rgbif >= 3.9 warns
# on every such call, but the Backbone key is intended here. Only that warning,
# and only for this call, is muffled; any other warning passes through.
.gbif_occ_count <- function(...) {
	withCallingHandlers(rgbif::occ_count(...), warning = function(w) {
		if (grepl("Numeric taxonomic keys detected", conditionMessage(w), fixed = TRUE)) {
			invokeRestart("muffleWarning")
		}
	})
}

.gbif_print_counts <- function(counts, has_xy, spatial_issue, wkt) {
	l <- sprintf(
		"%-29s : %10d",
		c("Total number (all records)", "Kept records"),
		c(counts[["total"]], counts[["kept"]])
	)
	w <- max(nchar(l)) + 4
	message(
		paste0(
			"|", strrep("-", w - 2), "|\n| ",
			paste(l, collapse = " |\n| "),
			" |\n|", strrep("-", w - 2),
			"|"
		)
	)
	fmt <- function(x) if (is.null(x)) "NULL" else as.character(x)
	message("| Kept records according to parameters:")
	if (is.null(wkt)) {
		message(
			sprintf("| spatial_issue = %s, has_xy = %s", fmt(spatial_issue), fmt(has_xy))
		)
	} else {
		message(
			sprintf(
				"| spatial_issue = %s, has_xy = TRUE by default ('geo' was set)",
				fmt(spatial_issue)
			)
		)
	}
}

# auto rule (counted within the 'geo' box)
.gbif_route <- function(n, grain_km, has_xy = TRUE) {
	# records without coordinates cannot be gridded: search, or download above
	if (!isTRUE(has_xy)) return(if (n <= .GBIF_AUTO_FINE) "search" else "download")
	thr <- if (grain_km >= 10) .GBIF_AUTO_COARSE else .GBIF_AUTO_FINE
	if (n <= thr) return("search")
	if (grain_km < 10) return("download")
	# grid needs protolite: without it, search up to the fine-grain search limit
	if (!.gbif_has_protolite() && n <= .GBIF_AUTO_FINE) return("search_noproto")
	"grid"
}

# GBIF credentials from arguments or environment variables ("" if missing)
.gbif_creds <- function(user, pwd, email) {
	pick <- function(x, env) if (is.null(x)) Sys.getenv(env) else x
	c(user = pick(user, "GBIF_USER"), pwd = pick(pwd, "GBIF_PWD"),
		email = pick(email, "GBIF_EMAIL"))
}


#############################################################
### HTTP
#############################################################

# Error of a GBIF request that failed for good: get_gbif() turns it into one
# short warning (error_skip = TRUE) or error, without the URL
.gbif_request_error <- function(attempts, cause, url) {
	structure(class = c("gbif_request_error", "error", "condition"), list(
		message = paste0("GBIF request failed after ", attempts, " attempt(s) (",
			cause, "): ", url),
		call = NULL, attempts = attempts, cause = cause, url = url))
}

# One GET with retries; returns the parsed JSON list.
# Back-off 2, 4, 8 ... s (max 60); HTTP 429 'Retry-After' respected; other
# client errors stop at once.
.gbif_get_json <- function(url, ntries = 10) {
	last <- "no attempt made"
	for (j in seq_len(ntries)) {
		r <- tryCatch(
			curl::curl_fetch_memory(url, handle = .gbif_handle()),
			error = function(e) e
		)
		if (!inherits(r, "error") && r$status_code == 200) {
			txt <- rawToChar(r$content)
			Encoding(txt) <- "UTF-8"
			return(jsonlite::fromJSON(txt, simplifyVector = TRUE))
		}
		wait <- min(2^j, 60)
		if (inherits(r, "error")) {
			last <- conditionMessage(r)
		} else {
			last <- paste("HTTP", r$status_code)
			if (r$status_code >= 400 && r$status_code < 500 && r$status_code != 429) {
				stop(.gbif_request_error(j, last, url))
			}
			if (r$status_code == 429) {
				h <- curl::parse_headers_list(r$headers)
				ra <- suppressWarnings(as.numeric(h[["retry-after"]]))
				if (length(ra) == 1 && !is.na(ra)) wait <- max(wait, ra)
				if (!isTRUE(getOption("gbif.range.quiet"))) {
					.progress_message("GBIF asked to slow down (HTTP 429, too many requests): waiting ", wait, " s")
				}
			}
		}
		if (j < ntries) Sys.sleep(wait)
	}
	stop(.gbif_request_error(ntries, last, url))
}

# Fetches 'urls' with 'conn' requests in flight (the next one starts when one
# finishes, so queued requests cannot time out). Stops starting new ones at the
# first 429 / 5xx / error; those and the unsent ones are then fetched one at a
# time with .gbif_get_json() (back-off). 'state$throttled' is set after a 429
# so that later phases run one at a time.
.gbif_multi <- function(urls, conn, ntries, state) {
	n <- length(urls)
	if (isTRUE(state$throttled)) conn <- 1
	pool <- curl::new_pool(host_con = conn, total_con = conn)
	res <- vector("list", n)
	json <- vector("list", n)
	t_start <- rep(NA_real_, n)
	req_sec <- rep(NA_real_, n)
	next_i <- 0L
	stop_flag <- FALSE
	parse <- function(r) {
		txt <- rawToChar(r$content)
		Encoding(txt) <- "UTF-8"
		jsonlite::fromJSON(txt, simplifyVector = TRUE)
	}

	finish <- function(ii, r) {
		req_sec[ii] <<- as.numeric(Sys.time()) - t_start[ii]
		res[[ii]] <<- r
		st <- if (is.null(r$status_code)) NA_integer_ else as.integer(r$status_code)
		if (is.na(st) || st == 429 || st >= 500) stop_flag <<- TRUE
		if (st %in% 429) state$throttled <- TRUE
		if (identical(st, 200L)) {
			# parsed here so the progress line follows the records received
			json[[ii]] <<- tryCatch(parse(r), error = function(e) NULL)
			.progress_tick("get_gbif", NROW(json[[ii]]$results))
		}
		add_next()
	}
	add_next <- function() {
		if (stop_flag || next_i >= n) return(invisible(NULL))
		next_i <<- next_i + 1L
		ii <- next_i
		t_start[ii] <<- as.numeric(Sys.time())
		curl::curl_fetch_multi(urls[ii], handle = .gbif_handle(), pool = pool,
			done = function(r) finish(ii, r),
			fail = function(e) finish(ii, list(status_code = NA_integer_,
				error = paste(as.character(e), collapse = " "))))
	}

	for (k in seq_len(min(conn, n))) add_next()
	curl::multi_run(pool = pool)

	todo <- which(vapply(json, is.null, logical(1)))
	for (i in todo) {
		json[[i]] <- .gbif_get_json(urls[i], ntries)
		.progress_tick("get_gbif", NROW(json[[i]]$results))
	}

	state$n_req <- state$n_req + n
	state$n_retried <- state$n_retried + length(todo)
	state$req_sec <- c(state$req_sec, req_sec[!is.na(req_sec)])
	json
}

# Raw GET of several URLs, 'conn' in flight. 200 and 204 (empty tile) are fine;
# anything else is retried one at a time with back-off. Returns raw bodies
# (raw(0) for empty tiles).
.gbif_fetch_raw <- function(urls, conn = 3, ntries = 10, progress = FALSE) {
	who <- if (isTRUE(progress)) "get_gbif" else ""
	.progress_total(who, length(urls))
	n <- length(urls)
	pool <- curl::new_pool(host_con = conn, total_con = conn)
	res <- vector("list", n)
	next_i <- 0L
	stop_flag <- FALSE
	finish <- function(ii, r) {
		res[[ii]] <<- r
		st <- if (is.null(r$status_code)) NA_integer_ else as.integer(r$status_code)
		if (!st %in% c(200L, 204L)) stop_flag <<- TRUE else .progress_tick(who)
		add_next()
	}
	add_next <- function() {
		if (stop_flag || next_i >= n) return(invisible(NULL))
		next_i <<- next_i + 1L
		ii <- next_i
		curl::curl_fetch_multi(urls[ii], handle = .gbif_handle(), pool = pool,
			done = function(r) finish(ii, r),
			fail = function(e) finish(ii, list(status_code = NA_integer_)))
	}
	for (k in seq_len(min(conn, n))) add_next()
	curl::multi_run(pool = pool)

	out <- vector("list", n)
	for (i in seq_len(n)) {
		r <- res[[i]]
		ok <- !is.null(r) && as.integer(r$status_code) %in% c(200L, 204L)
		j <- 0
		while (!ok && j < ntries) {
			j <- j + 1
			Sys.sleep(min(2^j, 60))
			r <- tryCatch(curl::curl_fetch_memory(urls[i], handle = .gbif_handle()),
				error = function(e) list(status_code = NA_integer_,
					error = conditionMessage(e)))
			ok <- as.integer(r$status_code) %in% c(200L, 204L)
		}
		if (ok && j > 0) .progress_tick(who)
		if (!ok) {
			cause <- if (is.na(r$status_code)) {
				if (is.null(r$error)) "no answer" else r$error
			} else paste("HTTP", r$status_code)
			stop(.gbif_request_error(j + 1, cause, urls[i]))
		}
		out[[i]] <- if (as.integer(r$status_code) == 204L) raw(0) else r$content
	}
	out
}


#############################################################
### Search: windows and paging
#############################################################

# Keeps exactly 'fields' (missing ones as NA), in that order; flattens any
# nested column; key/ID fields as character without scientific notation.
.gbif_select_fields <- function(res, fields) {
	n <- NROW(res)
	out <- lapply(fields, function(f) {
		if (n == 0 || !f %in% names(res)) return(rep(NA, n))
		v <- res[[f]]
		if (is.data.frame(v) || is.list(v)) {
			v <- vapply(seq_len(n), function(i) {
				x <- if (is.data.frame(v)) unlist(v[i, ]) else unlist(v[[i]])
				if (length(x) == 0) NA_character_ else paste(x, collapse = "|")
			}, character(1))
		}
		if (f %in% c("key", "gbifID")) {
			v <- if (is.numeric(v)) format(v, scientific = FALSE, trim = TRUE) else as.character(v)
			v[v %in% "NA"] <- NA_character_
		}
		v
	})
	names(out) <- fields
	as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)
}

# Box c(xmin, xmax, ymin, ymax) of a rectangular WKT polygon (NULL = world)
.gbif_wkt_box <- function(g) {
	if (is.null(g)) return(c(-180, 180, -90, 90))
	v <- as.numeric(regmatches(g, gregexpr("-?[0-9]+\\.?[0-9]*([eE][-+]?[0-9]+)?", g))[[1]])
	xs <- v[c(TRUE, FALSE)]
	ys <- v[c(FALSE, TRUE)]
	c(min(xs), max(xs), min(ys), max(ys))
}

# k x k sub-boxes of a box
.gbif_split_box <- function(b, k = 2) {
	xs <- seq(b[1], b[2], length.out = k + 1)
	ys <- seq(b[3], b[4], length.out = k + 1)
	out <- list()
	for (i in seq_len(k)) for (j in seq_len(k)) {
		out[[length(out) + 1]] <- c(xs[i], xs[i + 1], ys[j], ys[j + 1])
	}
	out
}

# Counter-clockwise WKT polygon of a box
.gbif_box_wkt <- function(b) {
	f <- function(v) format(v, digits = 15, scientific = FALSE, trim = TRUE)
	paste0("POLYGON((", f(b[1]), " ", f(b[3]), ", ", f(b[2]), " ", f(b[3]), ", ",
		f(b[2]), " ", f(b[4]), ", ", f(b[1]), " ", f(b[4]), ", ",
		f(b[1]), " ", f(b[3]), "))")
}

.gbif_build_query <- function(sp.key, has_xy, spatial_issue, geometry, absences) {
	q <- paste0(.gbif_api(), "/v1/occurrence/search?taxonKey=", sp.key)
	if (!is.null(has_xy)) q <- paste0(q, "&hasCoordinate=", tolower(has_xy))
	if (!is.null(spatial_issue)) {
		q <- paste0(q, "&hasGeospatialIssue=", tolower(spatial_issue))
	}
	if (!is.null(geometry)) q <- paste0(q, "&geometry=", curl::curl_escape(geometry))
	# rgbif's default (occurrenceStatus = PRESENT) unless absences are wanted;
	# 1.9.2 could never return absences because of that default
	if (!isTRUE(absences)) q <- paste0(q, "&occurrenceStatus=PRESENT")
	q
}

# All pages of one window, one request at a time. The first page gives the
# exact count: a window above 'limit_total' (the density map can undercount)
# is split and each part fetched on its own, so no record is cut off.
.gbif_search_window <- function(sp.key, has_xy, spatial_issue, geometry,
	limit_total, fields, ntries = 10, absences = FALSE) {

	q <- .gbif_build_query(sp.key, has_xy, spatial_issue, geometry, absences)
	pages <- list()
	got <- 0
	target <- limit_total
	repeat {
		lim <- min(300, target - got)
		if (lim <= 0) break
		j <- .gbif_get_json(paste0(q, "&limit=", lim, "&offset=", got), ntries)
		if (got == 0 && j$count > limit_total && limit_total >= 10000) {
			b <- .gbif_wkt_box(geometry)
			if ((b[2] - b[1]) > 1e-4 && (b[4] - b[3]) > 1e-4) {
				parts <- .gbif_split_box(b, k = if (is.null(geometry)) 3 else 2)
				ds <- lapply(parts, function(p) {
					.gbif_search_window(sp.key, has_xy, spatial_issue, .gbif_box_wkt(p),
						limit_total, fields, ntries, absences)
				})
				ds <- ds[!vapply(ds, is.null, logical(1))]
				if (length(ds) == 0) return(NULL)
				return(do.call(rbind, ds))
			}
			warning("A search window holds ", j$count, " records and cannot be split ",
				"further: only the first ", limit_total, " are kept", call. = FALSE)
		}
		target <- min(target, j$count)
		nr <- NROW(j$results)
		.progress_tick("get_gbif", nr)
		if (nr > 0) pages[[length(pages) + 1]] <- .gbif_select_fields(j$results, fields)
		got <- got + nr
		if (nr == 0 || isTRUE(j$endOfRecords) || got >= target) break
	}
	if (got == 0) return(NULL)
	do.call(rbind, pages)
}

# All windows: phase 1 = first page of every window (gives the counts),
# phase 2 = all remaining pages, 'conn' requests in flight. Returns one
# data.frame (or NULL) per window.
.gbif_fetch_parallel <- function(windows, sp.key, has_xy, spatial_issue,
	limit_total, fields, ntries, absences, conn, verbose = TRUE) {

	state <- new.env()
	state$throttled <- FALSE
	state$n_req <- 0
	state$n_retried <- 0
	state$req_sec <- numeric(0)

	qs <- vapply(windows, function(g) {
		.gbif_build_query(sp.key, has_xy, spatial_issue, g, absences)
	}, character(1))
	lim1 <- min(300, limit_total)
	fmt <- function(x) format(x, scientific = FALSE, trim = TRUE)

	p1 <- .gbif_multi(paste0(qs, "&limit=", lim1, "&offset=0"), conn, ntries, state)
	counts <- vapply(p1, function(j) min(j$count, limit_total), numeric(1))
	# windows above the limit: fetched by .gbif_search_window(), which splits them
	big <- vapply(p1, function(j) j$count, numeric(1)) > limit_total & limit_total >= 10000
	counts[big] <- 0
	# their first page is fetched again by .gbif_search_window()
	for (w in which(big)) .progress_tick("get_gbif", -NROW(p1[[w]]$results))

	job_w <- integer(0)
	job_off <- numeric(0)
	for (w in seq_along(qs)) {
		if (counts[w] > lim1) {
			offs <- seq(lim1, counts[w] - 1, by = 300)
			job_w <- c(job_w, rep(w, length(offs)))
			job_off <- c(job_off, offs)
		}
	}
	p2 <- if (length(job_w) > 0) {
		lims <- pmin(300, counts[job_w] - job_off)
		.gbif_multi(paste0(qs[job_w], "&limit=", fmt(lims), "&offset=", fmt(job_off)),
			conn, ntries, state)
	} else list()

	out <- lapply(seq_along(qs), function(w) {
		if (big[w]) {
			return(.gbif_search_window(sp.key, has_xy, spatial_issue, windows[[w]],
				limit_total, fields, ntries, absences))
		}
		js <- c(list(p1[[w]]), p2[job_w == w])  # offsets ascending within a window
		pages <- lapply(js, function(j) {
			if (NROW(j$results) > 0) .gbif_select_fields(j$results, fields) else NULL
		})
		pages <- pages[!vapply(pages, is.null, logical(1))]
		if (length(pages) == 0) return(NULL)
		d <- do.call(rbind, pages)
		if (nrow(d) > counts[w]) d <- d[seq_len(counts[w]), , drop = FALSE]
		d
	})

	# get_gbif() reports the records and time, with this note when it applies
	attr(out, "throttled") <- isTRUE(state$throttled)
	out
}


#############################################################
### Density maps (grid outputs and search windows)
#############################################################

.gbif_basis_param <- function(basis) {
	if (is.null(basis)) return("")
	paste0("&basisOfRecord=", basis, collapse = "")
}

.gbif_tile_xy <- function(lon, lat, z) {
	lat <- pmin(pmax(lat, -.GBIF_LAT_MAX), .GBIF_LAT_MAX)
	r <- lat * pi / 180
	nt <- 2^z
	c(x = min(max(floor((lon + 180) / 360 * nt), 0), nt - 1),
	  y = min(max(floor((1 - log(tan(r) + 1 / cos(r)) / pi) / 2 * nt), 0), nt - 1))
}

# Integer cell index at zoom z; corner = TRUE for map cells (placed by their
# corner: round), FALSE for records (floor).
.gbif_cell_xy <- function(lon, lat, z, corner = FALSE) {
	npx <- 2^z * 512
	lat <- pmin(pmax(lat, -.GBIF_LAT_MAX), .GBIF_LAT_MAX)
	r <- lat * pi / 180
	fx <- (((lon + 180) %% 360) / 360) * npx
	fy <- (1 - log(tan(r) + 1 / cos(r)) / pi) / 2 * npx
	if (corner) cbind(round(fx) %% npx, round(fy)) else cbind(floor(fx) %% npx, floor(fy))
}

# Cells (lon, lat, n) of the species' density map at zoom z inside 'ext'
# (c(xmin, xmax, ymin, ymax)); edge-buffer copies removed by integer cell index.
.gbif_density_cells <- function(sp.key, ext, z = 2, conn = 3, extra = "", ntries = 10,
	progress = FALSE) {
	a <- .gbif_tile_xy(ext[1], ext[4], z)  # top-left
	b <- .gbif_tile_xy(ext[2], ext[3], z)  # bottom-right
	tl <- expand.grid(x = a[["x"]]:b[["x"]], y = a[["y"]]:b[["y"]])
	urls <- paste0(.gbif_api(), "/v2/map/occurrence/density/", z, "/", tl$x, "/", tl$y,
		".mvt?srs=EPSG:3857&taxonKey=", sp.key, extra)
	bodies <- .gbif_fetch_raw(urls, conn = conn, ntries = ntries, progress = progress)

	cells <- list()
	for (i in seq_along(bodies)) {
		if (length(bodies[[i]]) == 0) next
		lyr <- protolite::read_mvt_data(bodies[[i]], as_latlon = TRUE,
			zxy = c(z, tl$x[i], tl$y[i]))
		for (l in lyr) for (f in l$features) {
			cells[[length(cells) + 1]] <- c(f$geometry[1, 1], f$geometry[1, 2],
				as.numeric(f$attributes$total))
		}
	}
	if (length(cells) == 0) {
		return(data.frame(lon = numeric(0), lat = numeric(0), n = numeric(0)))
	}
	.gbif_dedup_cells(do.call(rbind, cells), z)
}

# Map features (matrix lon, lat, n) -> one row per cell. Tiles include an edge
# buffer (~40% of features are copies), and copies across the antimeridian come
# with lon < -180 or >= 180: wrap longitudes, then de-duplicate by integer
# global cell index (matching coordinates misses copies through rounding noise).
.gbif_dedup_cells <- function(m, z) {
	m[, 1] <- ((m[, 1] + 180) %% 360) - 180
	npx <- 2^z * 512
	r <- pmin(pmax(m[, 2], -.GBIF_LAT_MAX), .GBIF_LAT_MAX) * pi / 180
	gx <- round((m[, 1] + 180) / 360 * npx) %% npx
	gy <- round((1 - log(tan(r) + 1 / cos(r)) / pi) / 2 * npx)
	keep <- !duplicated(cbind(gx, gy))
	data.frame(lon = m[keep, 1], lat = m[keep, 2], n = m[keep, 3])
}

# Search windows (WKT polygons) for 'geo' (SpatExtent), built from one coarse
# density map (no occ_count() calls): start from a 3 x 3 grid, split each box
# 2 x 2 until it holds <= max_n estimated records or is smaller than ~2 cells;
# drop empty boxes. Polar strips beyond +/-85.05 deg (no map data) always get
# their own windows.
.gbif_windows_from_tiles <- function(sp.key, geo, z = .GBIF_WINDOW_Z, max_n = 8000,
	conn = 3, verbose = TRUE, ntries = 10) {

	lat_max <- .GBIF_LAT_MAX
	ext <- c(geo$xmin, geo$xmax, geo$ymin, geo$ymax)
	cells <- .gbif_density_cells(sp.key, ext, z = z, conn = conn, ntries = ntries)
	min_size <- 2 * 360 / (512 * 2^z)  # ~2 cells (degrees of longitude)

	# a cell is placed by one corner point but covers ~1 cell width: a box is
	# only treated as empty if no cell lies within one cell width of it
	cw <- 360 / (512 * 2^z)
	near_any <- function(b) {
		any(cells$lon >= b[1] - cw & cells$lon < b[2] + cw &
			cells$lat >= b[3] - cw & cells$lat < b[4] + cw)
	}
	count_in <- function(b) {
		sum(cells$n[cells$lon >= b[1] & cells$lon < b[2] &
			cells$lat >= b[3] & cells$lat < b[4]])
	}

	core <- c(ext[1], ext[2], max(ext[3], -lat_max), min(ext[4], lat_max))
	queue <- list()
	if (core[4] > core[3]) {
		xs <- seq(core[1], core[2], length.out = 4)
		ys <- seq(core[3], core[4], length.out = 4)
		for (i in 1:3) for (j in 1:3) queue[[length(queue) + 1]] <- c(xs[i], xs[i + 1], ys[j], ys[j + 1])
	}
	# include the outer edges in the last boxes (cells exactly on xmax / ymax)
	eps <- 1e-9
	leaves <- list()
	est <- numeric(0)
	while (length(queue) > 0) {
		b <- queue[[1]]
		queue[[1]] <- NULL
		bb <- b
		if (abs(bb[2] - core[2]) < eps) bb[2] <- bb[2] + 1e-6
		if (abs(bb[4] - core[4]) < eps) bb[4] <- bb[4] + 1e-6
		n_b <- count_in(bb)
		if (n_b == 0) {
			if (near_any(bb)) {
				leaves[[length(leaves) + 1]] <- b
				est <- c(est, 0)
			}
			next
		}
		small <- (b[2] - b[1]) < min_size || (b[4] - b[3]) < min_size / 2
		if (n_b <= max_n || small) {
			leaves[[length(leaves) + 1]] <- b
			est <- c(est, n_b)
			next
		}
		mx <- (b[1] + b[2]) / 2
		my <- (b[3] + b[4]) / 2
		queue <- c(queue, list(c(b[1], mx, b[3], my), c(mx, b[2], b[3], my),
			c(b[1], mx, my, b[4]), c(mx, b[2], my, b[4])))
	}

	windows <- vapply(leaves, .gbif_box_wkt, character(1))
	if (ext[4] > lat_max) windows <- c(windows, .gbif_box_wkt(c(ext[1], ext[2], lat_max, ext[4])))
	if (ext[3] < -lat_max) windows <- c(windows, .gbif_box_wkt(c(ext[1], ext[2], ext[3], -lat_max)))

	if (isTRUE(verbose) && any(est > 10000)) {
		.progress_message("Note: some dense areas hold > 10,000 records in one window (slower paging there)")
	}
	windows
}

# One round of the occ_count() discovery: list(good windows, boxes to split
# again) per split box -> all good windows and all boxes to split.
# FIX 2.0.0 (1.9.2 line 701): the second NULL removal was applied to the good
# windows with the indices of the boxes to split, which could silently drop
# valid windows when a split failed.
.gbif_merge_split <- function(m.process) {
	all.good <- lapply(m.process, function(y) y[[1]])
	all.good[vapply(all.good, is.null, logical(1))] <- NULL
	all.bad <- lapply(m.process, function(y) y[[2]])
	all.bad[vapply(all.bad, is.null, logical(1))] <- NULL
	list(good = unlist(all.good, recursive = FALSE),
		bad = unlist(all.bad, recursive = FALSE))
}

# Fallback window discovery with occ_count() (1.9.2 logic, 1 s pause per
# split), used when the density map cannot be used (has_xy not TRUE,
# spatial_issue not FALSE, protolite missing, or an empty map).
.gbif_windows_occcount <- function(sp.key, geo, has_xy, spatial_issue) {
	# Start with 10 tiles
	tile.100 <- make_tiles(geo, ntiles = 10, sext = TRUE)
	geo.tiles <- tile.100[[1]]
	geo.meta <- lapply(tile.100[[2]], function(x) x[])

	# Number of records in each tile
	gbif.tiles <- vapply(
		geo.tiles,
		function(x) {
			.gbif_occ_count(
				taxonKey = sp.key,
				hasCoordinate = has_xy,
				hasGeospatialIssue = spatial_issue,
				geometry = x
			)
		},
		FUN.VALUE = numeric(1)
	)

	# Fragment each tile until it holds < 10,000 records
	keep.tiles <- lapply(seq_along(gbif.tiles), function(x) {
		tile.n <- gbif.tiles[x]
		if (tile.n == 0) return(NULL)
		if (tile.n < 10000) return(geo.tiles[x])

		new.geo <- list(geo.meta[[x]])
		pol.store <- list()
		while (length(new.geo) != 0) {
			m.process <- lapply(seq_along(new.geo), function(y) {
				Sys.sleep(1)  # back-to-back occ_count() calls trigger HTTP 429

				# Convert to extent and create 5 new micro tiles
				new.ext <- terra::ext(new.geo[[y]])
				micro.100 <- make_tiles(new.ext, ntiles = 5, sext = TRUE)
				if (is.null(micro.100)) return(list(NULL, NULL))
				micro.tiles <- micro.100[[1]]
				micro.meta <- lapply(micro.100[[2]], function(z) z[])

				# Count records again; a failed count (e.g. a polygon too small for
				# GBIF) counts as 0. FIX 2.0.0: 1.9.2 used try() inside
				# vapply(numeric(1)), so one failed count stopped the whole retrieval.
				gbif.micro <- vapply(
					micro.tiles,
					function(z) {
						tryCatch(
							.gbif_occ_count(
								taxonKey = sp.key,
								hasCoordinate = has_xy,
								hasGeospatialIssue = spatial_issue,
								geometry = z
							),
							error = function(e) 0
						)
					},
					FUN.VALUE = numeric(1)
				)

				goody <- micro.tiles[gbif.micro < 10000 & gbif.micro != 0]
				bady <- micro.meta[!gbif.micro < 10000 & gbif.micro != 0]
				list(goody, bady)
			})

			merged <- .gbif_merge_split(m.process)
			pol.store <- c(pol.store, merged$good)
			new.geo <- merged$bad

			# Remove too small windows (for "invisible" duplicated records)
			inf.id <- vapply(new.geo, function(y) (y[2] - y[1]) < 1e-7, FUN.VALUE = logical(1))
			new.geo <- new.geo[!inf.id]
		}
		unlist(pol.store, recursive = FALSE)
	})
	unlist(keep.tiles)
}


#############################################################
### The three retrieval methods
#############################################################

# Records from the occurrence search API (all windows), one data.frame with
# exactly 'fields', or NULL. Errors propagate to get_gbif().
.gbif_search <- function(sp.key, geo, n_records, has_xy, spatial_issue, fields,
	ntries, absences, verbose) {

	windows <- list(geo$wkt)
	limit <- .GBIF_WINDOW_MAX
	if (!isTRUE(has_xy)) {
		# Records without coordinates lie in no window: the box cannot be cut,
		# so the whole query is paged at once (up to the search cap)
		limit <- .GBIF_SEARCH_CAP
	} else if (n_records > .GBIF_WINDOW_MAX) {
		use_tiles <- isTRUE(has_xy) && isFALSE(spatial_issue) &&
			.gbif_has_protolite()
		w <- if (use_tiles) {
			.gbif_windows_from_tiles(sp.key, geo$ext, verbose = verbose, ntries = ntries)
		} else character(0)
		if (length(w) == 0) {
			# no usable map: 1.9.2 discovery with occ_count()
			if (isTRUE(verbose)) .progress_message("...(> 10'000 records) retrieving tiles...")
			w <- .gbif_windows_occcount(sp.key, geo$ext, has_xy, spatial_issue)
		} else if (isTRUE(verbose)) {
			.progress_message("...(> 10'000 records) retrieving ", length(w), " tiles...")
		}
		windows <- as.list(w)
	}
	conn <- getOption("gbif.range.connections", 2)
	pages <- if (conn > 1) {
		.gbif_fetch_parallel(windows, sp.key, has_xy, spatial_issue, limit,
			fields, ntries, absences, conn, verbose)
	} else {
		lapply(windows, function(g) {
			.gbif_search_window(sp.key, has_xy, spatial_issue, g, limit,
				fields, ntries, absences)
		})
	}
	throttled <- isTRUE(attr(pages, "throttled"))
	pages <- pages[!vapply(pages, is.null, logical(1))]
	if (length(pages) == 0) return(NULL)
	out <- do.call(rbind, pages)
	attr(out, "throttled") <- throttled
	out
}

# Predicates of one GBIF download request.
# Only when given (pred_within(NULL) fails for a global query). Establishment
# is filtered by GBIF, with the rule of the local filter (selected values or
# no value): SIMPLE_CSV has no degreeOfEstablishment column.
.gbif_download_preds <- function(sp.key, geo, has_xy, spatial_issue, establishment) {
	preds <- list(rgbif::pred("taxonKey", sp.key))
	if (!is.null(has_xy)) preds <- c(preds, list(rgbif::pred("hasCoordinate", has_xy)))
	if (!is.null(spatial_issue)) preds <- c(preds, list(rgbif::pred("hasGeospatialIssue", spatial_issue)))
	if (!is.null(geo$wkt)) preds <- c(preds, list(rgbif::pred_within(geo$wkt)))
	c(preds, list(rgbif::pred_or(
		rgbif::pred_in("degreeOfEstablishment", establishment),
		rgbif::pred_isnull("degreeOfEstablishment"))))
}

# Records from one GBIF download (occ_download), with the key and DOI.
.gbif_download <- function(sp.key, geo, has_xy, spatial_issue, establishment,
	creds, verbose) {
	preds <- .gbif_download_preds(sp.key, geo, has_xy, spatial_issue, establishment)
	req_id <- do.call(rgbif::occ_download, c(preds, list(
		format = "SIMPLE_CSV",
		curlopts = list(http_version = 2),
		user = creds[["user"]],
		pwd = creds[["pwd"]],
		email = creds[["email"]]
	)))
	if (isTRUE(verbose)) message(">>> Download request ID: ", req_id)
	rgbif::occ_download_wait(req_id, status_ping = 5,
		curlopts = list(http_version = 2), quiet = !isTRUE(verbose))
	download <- rgbif::occ_download_get(req_id)
	data <- as.data.frame(rgbif::occ_download_import(download))
	list(data = data, key = as.character(req_id), doi = attr(req_id, "doi"))
}

# Grid output: one point per occupied ~10 km cell (cell centre) with the map
# count 'n'. Taxon, basis, time_period (as year) and geo (box) are applied by
# GBIF; with a time_period, GBIF's year filter leaves out records without a
# year. Contributing datasets (for get_doi()) in attr(x, "datasets").
.gbif_grid <- function(sp.key, sp_name, geo, basis, time_period, ntries = 10) {
	if (!.gbif_has_protolite()) {
		stop("method = 'grid' needs the 'protolite' package: install.packages('protolite')",
			call. = FALSE)
	}
	z <- .GBIF_GRID_Z
	yr <- if (!identical(as.numeric(range(time_period)), c(1000, 3000))) {
		paste0("&year=", min(time_period), ",", max(time_period))
	} else ""
	extra <- paste0(.gbif_basis_param(basis), yr)
	ext <- c(geo$ext$xmin, geo$ext$xmax, geo$ext$ymin, geo$ext$ymax)

	cells <- .gbif_density_cells(sp.key, ext, z = z, conn = 3, extra = extra,
		ntries = ntries, progress = TRUE)
	npx <- 2^z * 512
	xy <- .gbif_cell_xy(cells$lon, cells$lat, z, corner = TRUE)
	lon <- (xy[, 1] + 0.5) / npx * 360 - 180
	lat <- atan(sinh(pi * (1 - 2 * (xy[, 2] + 0.5) / npx))) * 180 / pi
	keep <- lon >= ext[1] & lon <= ext[2] & lat >= ext[3] & lat <= ext[4]
	out <- data.frame(
		input_search = rep(sp_name, sum(keep)),
		decimalLongitude = lon[keep],
		decimalLatitude = lat[keep],
		n = cells$n[keep],
		stringsAsFactors = FALSE
	)

	# Contributing datasets (one search request, no records)
	q <- paste0(.gbif_build_query(sp.key, TRUE, FALSE, geo$wkt, FALSE), extra,
		"&limit=0&facet=datasetKey&facetLimit=100000")
	ds <- tryCatch({
		j <- .gbif_get_json(q, ntries)
		cnt <- j$facets$counts[[1]]
		data.frame(datasetKey = cnt$name, count = cnt$count, stringsAsFactors = FALSE)
	}, error = function(e) {
		warning("Could not retrieve the contributing datasets (needed by get_doi()): ",
			conditionMessage(e), call. = FALSE)
		data.frame(datasetKey = character(0), count = numeric(0))
	})
	attr(out, "datasets") <- ds
	out
}

# Record-level filters that cannot apply to grid outputs: one warning naming
# those changed from their default
.gbif_grid_warn <- function(args) {
	defaults <- list(has_xy = TRUE, spatial_issue = FALSE, duplicates = FALSE,
		absences = FALSE,
		establishment = c('native', 'casual', 'released', 'reproducing',
			'established', 'colonising', 'invasive', 'widespreadInvasive',
			'spreading', 'naturalized'),
		add_infos = NULL, identic_xy = FALSE, wConverted_xy = TRUE, centroids = FALSE)
	changed <- names(defaults)[!vapply(names(defaults), function(a) {
		identical(args[[a]], defaults[[a]])
	}, logical(1))]
	if (length(changed)) {
		warning("method = 'grid' applies only taxon, 'basis', 'time_period' and 'geo'; ",
			"these arguments were ignored: ", paste(changed, collapse = ", "),
			". Use method = 'search' or 'download' for record-level filters.", call. = FALSE)
	}
	invisible(changed)
}
