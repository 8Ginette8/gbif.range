### =========================================================================
### Elevation / depth band filter used by get_range(elevation = )
### =========================================================================
# gbif.range 2.0.0, from the prototype claude/code/elev_filter.R with the
# decided settings (Yohann, 2 Dec 2026): band = 0.5-99.5% quantiles of the
# record elevations +/- 100 m; min-max below 20 locations; nothing below 3
# locations; the range is clipped to the DEM cells inside the band, at the
# DEM's own resolution (no keep rule). Since 24 Dec 2026 the band uses only
# the locations kept for the range (inside the ecoregions, not isolated),
# instead of every location.

.ELEV <- list(quantiles = c(0.005, 0.995), margin = 100, min_n = 20, min_loc = 3)

# The DEM: TRUE -> read_env("elevation") cropped to 'range' (+1 degree);
# a SpatRaster -> its first layer. NULL when it can't be obtained.
.elev_dem <- function(elevation, range) {
	if (isTRUE(elevation)) {
		e <- terra::ext(range)
		e <- terra::ext(max(-180, e[1] - 1), min(180, e[2] + 1),
			max(-90, e[3] - 1), min(90, e[4] + 1))
		dem <- read_env("elevation", extent = e)
		if (is.null(dem)) return(NULL)
		return(dem)
	}
	dem <- elevation[[1]]
	if (!terra::is.lonlat(dem)) {
		stop("'elevation' must be a SpatRaster in longitude / latitude (EPSG:4326).")
	}
	dem
}

# Does the DEM extent cover the range extent (tolerance: one cell)?
.elev_covers <- function(dem, range) {
	d <- as.vector(terra::ext(dem)); r <- as.vector(terra::ext(range))
	tx <- terra::res(dem)[1] * 1.0001; ty <- terra::res(dem)[2] * 1.0001
	r[1] >= d[1] - tx && r[2] <= d[2] + tx && r[3] >= d[3] - ty && r[4] <= d[4] + ty
}

# Band c(low, high) in m from the elevation of unique locations (lon, lat
# matrix); NULL below .ELEV$min_loc locations with an elevation
.elev_band <- function(loc, dem) {
	z <- terra::extract(dem, loc)[, 1]
	z <- z[is.finite(z)]
	if (length(z) < .ELEV$min_loc) return(NULL)
	q <- if (length(z) < .ELEV$min_n) c(0, 1) else .ELEV$quantiles
	b <- stats::quantile(z, q, names = FALSE) + c(-.ELEV$margin, .ELEV$margin)
	attr(b, "locations") <- length(z)
	b
}

# Clip 'range' (SpatVector, one row per ecoregion) to the DEM cells in the
# band of 'loc' (the unique locations kept for the range: inside the
# ecoregions, not isolated). Returns list(range, info); 'range' unchanged
# when nothing can be done.
.elev_filter <- function(range, loc, elevation, verbose = TRUE) {
	info <- list(band = NULL, locations = 0, area_km2 = NA, area_removed_km2 = 0,
		applied = FALSE)
	# terra's own progress bars (large rasters, e.g. a marine range at ~2 km)
	# would break the console lines: off here, restored afterwards
	old.progress <- terra::terraOptions(print = FALSE)$progress
	terra::terraOptions(progress = 0)
	on.exit(terra::terraOptions(progress = old.progress), add = TRUE)
	dem <- .elev_dem(elevation, range)
	if (is.null(dem)) {
		warning("Elevation layer not available: range not filtered by elevation.",
			call. = FALSE)
		return(list(range = range, info = info))
	}
	b <- .elev_band(loc, dem)
	if (is.null(b)) {
		if (verbose) {
			message("Elevation filter: fewer than ", .ELEV$min_loc,
				" locations with an elevation, range not filtered.")
		}
		return(list(range = range, info = info))
	}
	info$locations <- attr(b, "locations"); info$band <- as.numeric(b)
	a0 <- sum(.ra_area(range))
	# One ecoregion (row) at a time, each on the DEM cropped to its own
	# extent: same cells as one mask of the whole range, but much faster and
	# lighter for very large ranges (e.g. a world-wide marine species: 2.4
	# instead of 8 min, 9 instead of 13 GB). touches = TRUE: cells along the
	# border are judged on their own elevation (centre-only masking would cut
	# the border everywhere).
	if (.progress_start("get_range", nrow(range), verbose)) {
		on.exit(.progress_end("get_range"), add = TRUE)
	}
	pieces <- list()
	for (i in seq_len(nrow(range))) {
		r <- range[i]
		d <- terra::mask(terra::crop(dem, r, snap = "out"), r, touches = TRUE)
		k <- terra::ifel(d >= b[1] & d <= b[2], 1, NA)
		p <- terra::as.polygons(k, dissolve = TRUE)
		if (nrow(p)) {
			x <- terra::intersect(r, p)
			if (nrow(x)) pieces[[length(pieces) + 1]] <- x
		}
		.progress_tick("get_range")
	}
	.progress_end("get_range")
	out <- if (length(pieces)) do.call(rbind, pieces) else range[0, ]
	if (!nrow(out)) {
		warning("No part of the range lies within the elevation band: range ",
			"not filtered by elevation.", call. = FALSE)
		return(list(range = range, info = info))
	}
	out <- out[, names(range)]
	a1 <- sum(.ra_area(out))
	info$area_km2 <- a1; info$area_removed_km2 <- a0 - a1; info$applied <- TRUE
	# the user's raster should cover the range (extent only, one-cell
	# tolerance; NA cells inside, e.g. a land-only layer, do not count).
	# Not for elevation = TRUE: its crop already covers the range + 1 degree.
	if (!isTRUE(elevation) && !.elev_covers(dem, range)) {
		warning(structure(class = c("gbif_range_elev_cover", "warning", "condition"),
			list(message = paste("The elevation raster covers only part of the",
				"range: the range outside it was removed."), call = NULL)))
	}
	if (verbose) {
		message("Elevation filter: band ", round(b[1]), " to ", round(b[2]), " m (",
			info$locations, " locations, ",
			if (info$locations < .ELEV$min_n) "min-max" else "0.5-99.5%",
			" +/- ", .ELEV$margin, " m); ", round(100 * (a0 - a1) / a0, 1),
			"% of the area removed")
	}
	list(range = out, info = info)
}
