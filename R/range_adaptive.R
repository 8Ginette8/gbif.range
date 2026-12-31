### =========================================================================
### Range builder used by get_range()
### =========================================================================
# gbif.range 2.0.0: the simplified "v9" algorithm (final settings of
# 1 Dec 2026). Internal functions only; see ?get_range for the user-facing
# description. Reference: claude/code/range_v9.R with
#   modifyList(V9, list(iso = "one", iso_d = 0.16, iso_N = 0, use_infl = FALSE,
#                       ev_pow = 0, small_e = 0, grain = 0, iso_in_eco = TRUE))
# Only the code paths these settings use are kept; every computation is the
# reference's (check_v9.R), plus the far-cluster rule of round 9 (3 Dec 2026;
# claude/gbif-range-far-cluster-test.md, check_far.R).
#
# Pipeline (one dial c: strict / balanced / inclusive = 1.0 / 1.6 / 2.2):
#   0. locations  records rounded to 4 decimals, duplicates dropped;
#                 records outside every ecoregion dropped first
#   1. isolation  (a) a group of <= 3 locations whose nearest other record
#                 is farther than 0.16 x c x L is removed; (b) far clusters:
#                 locations linked by steps <= 0.16 x c x L form clusters; a
#                 cluster (not the one with most locations) whose nearest
#                 other record is farther than 0.5 x L, with < 1% of the
#                 locations and < 10 occupied cells, is removed. Both farthest
#                 first, from 10 occupied cells on, at most 10% of cells
#   2. distance   per ecoregion: expected cells E = D x area (D = species
#                 cell density); spacing s = sqrt(area / max(cells, E) );
#                 r = max(c x s, 0.07 x c x L)
#   3. fill       when cells >= E and cells <= pi x c^2: the records reach
#                 max((c - 1) x L, r) (strict: reach 0, so r)
#   4. clip       buffer, cut to the ecoregion; the whole ecoregion when the
#                 distance spans it or reaches 10,000 km
# L = species extent (2 x 90th percentile of great-circle distances to the
# centre), km; counting cells of L / 50 (at least 1 km); groups = locations
# linked by steps <= 5% of L.

.RA <- list(
	c = c(strict = 1.0, balanced = 1.6, inclusive = 2.2),
	link = 0.05,       # groups: locations linked by steps <= link x L
	floor = 0.07,      # minimum distance = floor x c x L
	budget = 0.10,     # isolation removes at most this share of cells
	iso_d = 0.16,      # isolation distance = iso_d x c x L
	iso_size = 3,      # isolated groups have <= iso_size locations
	iso_start = 10,    # isolation from this number of occupied cells on
	far = 0.5,         # far clusters: nearest other record >= far x L (not scaled by strategy)
	far_share = 0.01,  # far clusters: fewer than far_share of the locations (and < iso_start cells)
	ext_q = 0.9,       # extent = 2 x this quantile of distances to the centre
	cell_div = 50,     # counting cells = L / cell_div (at least 1 km)
	quadsegs = 10,     # buffer segments per quarter circle
	R = 6371.0088      # mean Earth radius, km
)

# ---- geometry helpers ------------------------------------------------------
# 3D coordinates (km) of lon / lat in degrees
.ra_xyz <- function(lon, lat) {
	lo <- lon * pi / 180; la <- lat * pi / 180
	.RA$R * cbind(cos(la) * cos(lo), cos(la) * sin(lo), sin(la))
}
# chord -> great-circle distance, km
.ra_gc <- function(d) 2 * .RA$R * asin(pmin(d / (2 * .RA$R), 1))
# species extent L, km
.ra_extent <- function(xyz) {
	ctr <- colMeans(xyz); ctr <- ctr / sqrt(sum(ctr^2)) * .RA$R
	2 * as.numeric(stats::quantile(.ra_gc(sqrt(colSums((t(xyz) - ctr)^2))), .RA$ext_q))
}
# counting-cell size, km
.ra_s <- function(L) max(L / .RA$cell_div, 1)
# counting cells: id per point and cell centres
.ra_cells <- function(xyz, L) {
	s <- .ra_s(L)
	k <- paste(floor(xyz[, 1] / s), floor(xyz[, 2] / s), floor(xyz[, 3] / s))
	cid <- match(k, unique(k))
	list(cid = cid, ctr = rowsum(xyz, cid) / as.vector(table(cid)))
}
# single-linkage groups of cell centres at link x L
.ra_link <- function(ctr, L) {
	stats::cutree(stats::hclust(stats::dist(ctr), "single"),
		h = 2 * .RA$R * sin(min(.RA$link * L / (2 * .RA$R), pi / 2)))
}
# areas in km2; polygons reaching a pole are measured within +/-89.999
.ra_area <- function(v) {
	a <- terra::expanse(v, unit = "km"); bad <- !is.finite(a)
	if (any(bad)) {
		a[bad] <- terra::expanse(terra::crop(v[bad],
			terra::ext(-180, 180, -89.999, 89.999)), unit = "km")
	}
	a
}
# span of a polygon (km, from its bounding box)
.ra_span <- function(v) {
	b <- as.vector(terra::ext(v))
	ceq <- if (b[3] <= 0 && b[4] >= 0) 1 else cos(min(abs(b[3]), abs(b[4])) * pi / 180)
	111.32 * ((b[4] - b[3]) + min(b[2] - b[1], 180) * ceq)
}
# groups of points linked by chains of steps <= eps (exact single linkage),
# memory-light: points in one grid square of side eps / sqrt(3) are always
# linked; neighbouring squares (up to 2 apart) are joined when their closest
# pair is <= eps. Labels in order of first appearance.
.ra_comp <- function(xyz, eps) {
	n <- nrow(xyz); if (n < 2 || !(eps > 0)) return(rep(1L, n))
	s <- eps / sqrt(3); ijk <- floor(xyz / s)
	key <- paste(ijk[, 1], ijk[, 2], ijk[, 3]); uk <- unique(key); cid <- match(key, uk)
	cij <- ijk[match(uk, key), , drop = FALSE]; nc <- length(uk)
	members <- split(seq_len(n), cid)
	par <- seq_len(nc)
	root <- function(i) { while (par[i] != i) { par[i] <<- par[par[i]]; i <- par[i] }; i }
	off <- as.matrix(expand.grid(-2:2, -2:2, -2:2))
	off <- off[off[, 1] > 0 | (off[, 1] == 0 & (off[, 2] > 0 |
		(off[, 2] == 0 & off[, 3] > 0))), , drop = FALSE]
	off <- off[order(rowSums(abs(off))), , drop = FALSE]
	for (o in seq_len(nrow(off))) {
		nb <- match(paste(cij[, 1] + off[o, 1], cij[, 2] + off[o, 2],
			cij[, 3] + off[o, 3]), uk)
		for (i in which(!is.na(nb))) {
			ra <- root(i); rb <- root(nb[i]); if (ra == rb) next
			pa <- members[[i]]; pb <- members[[nb[i]]]
			if (length(pa) > length(pb)) { tmp <- pa; pa <- pb; pb <- tmp }
			if (min(FNN::get.knnx(xyz[pb, , drop = FALSE], xyz[pa, , drop = FALSE],
				k = 1)$nn.dist) <= eps) par[ra] <- rb
		}
	}
	g <- vapply(seq_len(nc), root, 0L)[cid]; match(g, unique(g))
}
# unique locations (rounded to 4 decimals)
.ra_loc <- function(occ) {
	unique(round(as.matrix(occ[, c("decimalLongitude", "decimalLatitude")]), 4))
}
.ra_key <- function(xy) paste(xy[, 1], xy[, 2])

# ---- 1. isolation ------------------------------------------------------------
# Keys of the locations removed as isolated
.ra_isolated <- function(loc, c) {
	if (nrow(loc) < 2) return(character(0))
	xyz <- .ra_xyz(loc[, 1], loc[, 2]); L <- .ra_extent(xyz)
	if (!is.finite(L) || L <= 0) return(character(0))
	cs <- .ra_cells(xyz, L); m <- nrow(cs$ctr)
	if (m < max(2, .RA$iso_start)) return(character(0))
	nn <- function(idx) .ra_gc(min(FNN::get.knnx(xyz[!idx, , drop = FALSE], xyz[idx, , drop = FALSE], k = 1)$nn.dist))
	cand <- list()
	# (a) small isolated groups
	g <- .ra_link(cs$ctr, L); sz <- tabulate(g)
	if (length(sz) >= 2) {
		gl <- g[cs$cid]; nloc <- tabulate(gl, nbins = length(sz))
		for (j in setdiff(which(nloc <= .RA$iso_size), which.max(sz))) {
			idx <- gl == j; d <- nn(idx)
			if (d >= .RA$iso_d * c * L) cand[[length(cand) + 1]] <- list(idx = idx, d = d)
		}
	}
	# (b) far clusters
	D <- .RA$iso_d * c * L
	cl <- .ra_comp(xyz, 2 * .RA$R * sin(min(D / (2 * .RA$R), pi / 2)))
	ncl <- tabulate(cl)
	if (length(ncl) >= 2) {
		for (j in setdiff(which(ncl < .RA$far_share * nrow(loc)), which.max(ncl))) {
			idx <- cl == j
			if (length(unique(cs$cid[idx])) >= .RA$iso_start) next
			d <- nn(idx)
			if (d >= .RA$far * L) cand[[length(cand) + 1]] <- list(idx = idx, d = d)
		}
	}
	if (!length(cand)) return(character(0))
	cap <- max(1, floor(.RA$budget * m)); gone <- rep(FALSE, nrow(loc)); used <- 0
	for (k in order(-vapply(cand, `[[`, 0, "d"))) {
		idx <- cand[[k]]$idx & !gone; if (!any(idx)) next
		n_cells <- length(unique(cs$cid[idx]))
		if (used + n_cells > cap) next
		gone <- gone | idx; used <- used + n_cells
	}
	.ra_key(loc[gone, , drop = FALSE])
}

# ---- 2-4. one range from a set of locations ----------------------------------
.ra_core <- function(loc, eco, field, c, buffer = NULL) {
	n <- nrow(loc); xyz <- .ra_xyz(loc[, 1], loc[, 2])
	L <- if (n >= 2) .ra_extent(xyz) else 0
	pv <- terra::vect(loc, type = "points", crs = "epsg:4326"); pv$.id <- seq_len(n)
	ix <- as.data.frame(terra::intersect(pv, eco[, field]))
	ix <- ix[!duplicated(ix$.id), ]
	eco_id <- ix[[field]][match(seq_len(n), ix$.id)]
	keep <- !is.na(eco_id)
	out <- list(range = NULL, extent_km = L, ecoregions = NULL)
	if (!any(keep)) return(out)
	# scales: groups, counting cells, species density D, minimum distance, reach
	grp <- if (n > 1 && L > 0) .ra_comp(xyz, .RA$link * L) else rep(1L, n)
	s50 <- .ra_s(L)
	ck50 <- paste(floor(xyz[, 1] / s50), floor(xyz[, 2] / s50), floor(xyz[, 3] / s50))
	ecos <- sort(unique(eco_id[keep]))
	er <- eco[eco[[field]][[1]] %in% ecos, field]
	A_e <- stats::setNames(.ra_area(er), er[[field]][[1]])
	span <- stats::setNames(vapply(seq_len(nrow(er)), function(j) .ra_span(er[j]), 0),
		er[[field]][[1]])
	D <- length(unique(ck50[keep])) / sum(A_e)
	r_min <- .RA$floor * c * L
	reach <- max(0, (c - 1) * L)
	pieces <- list(); whole <- character(); diag <- list()
	.progress_total("get_range", length(ecos))
	for (e in ecos) {
		idx <- which(keep & eco_id == e); n_e <- length(unique(ck50[idx]))
		A <- A_e[[e]]; E <- D * A
		# evidence: at least the expected number of cells; if not, the
		# distance comes from the expected count and nothing is filled
		evidence <- n_e >= E
		s <- sqrt(A / if (evidence) n_e else E)
		r <- max(c * s, r_min)
		fill <- evidence && c * sqrt(A / n_e) >= sqrt(A / pi)
		# manual override: one fixed distance, no fill
		if (!is.null(buffer)) { r <- buffer; fill <- FALSE }
		dist <- if (fill) max(reach, r) else r
		type <- if (fill) "fill" else "buffer"
		# from 10,000 km (a quarter of the Earth) terra::buffer() returns wrong
		# shapes or fails: such a distance takes the whole ecoregion
		if (dist >= min(span[[e]], 1e4)) {
			whole <- c(whole, e); type <- paste(type, "(whole)")
		} else {
			if (fill) {
				pts <- loc[idx[!duplicated(ck50[idx])], , drop = FALSE]
				geoms <- list(terra::vect(pts, type = "points", crs = "epsg:4326"))
			} else {
				geoms <- list()
				for (g in unique(grp[idx])) {
					pts <- unique(loc[idx[grp[idx] == g], , drop = FALSE])
					if (nrow(pts) >= 3) {
						h <- pts[grDevices::chull(pts), , drop = FALSE]
						if (abs(sum(h[, 1] * c(h[-1, 2], h[1, 2]) -
							c(h[-1, 1], h[1, 1]) * h[, 2])) / 2 > 1e-8) {
							geoms[[length(geoms) + 1]] <- terra::vect(list(rbind(h, h[1, ])),
								type = "polygons", crs = "epsg:4326")
							next
						}
					}
					geoms[[length(geoms) + 1]] <- if (nrow(pts) >= 2) {
						terra::vect(list(pts[order(pts[, 1], pts[, 2]), , drop = FALSE]),
							type = "lines", crs = "epsg:4326")
					} else {
						terra::vect(pts, type = "points", crs = "epsg:4326")
					}
				}
			}
			b <- terra::aggregate(terra::makeValid(do.call(rbind, lapply(geoms,
				function(v) terra::buffer(v, width = dist * 1000, quadsegs = .RA$quadsegs)))))
			x <- terra::intersect(b, er[er[[field]][[1]] == e, ])
			if (nrow(x)) { x$eco <- e; pieces[[length(pieces) + 1]] <- x[, "eco"] }
		}
		diag[[length(diag) + 1]] <- data.frame(ecoregion = e, locations = length(idx),
			cells = n_e, expected = round(E, 1), area_km2 = round(A), r_km = round(r),
			dist_km = round(dist), type = type)
		.progress_tick("get_range")
	}
	rng <- if (length(pieces)) do.call(rbind, pieces) else NULL
	if (length(whole)) {
		ef <- er[er[[field]][[1]] %in% whole, field]; names(ef) <- "eco"
		rng <- if (is.null(rng)) ef else rbind(rng, ef)
	}
	out$range <- rng; out$ecoregions <- do.call(rbind, diag)
	out
}

# ---- preparation: only the ecoregions holding records, repaired and merged ----
# Repair only the invalid geometries (makeValid() leaves valid ones
# unchanged, so maps are the same; repaired layers, e.g. in refits, are not
# repaired again)
.ra_repair <- function(e) {
	bad <- !terra::is.valid(e)
	if (!any(bad)) return(e)
	if (all(bad)) return(terra::makeValid(e))
	rbind(e[!bad], terra::makeValid(e[bad]))[order(c(which(!bad), which(bad)))]
}
.ra_prep <- function(eco, field, loc) {
	pv <- terra::vect(loc, type = "points", crs = "epsg:4326")
	hit <- rowSums(terra::relate(eco, pv, "intersects")) > 0
	e <- .ra_repair(eco[hit, field])
	if (anyDuplicated(e[[field]][[1]])) e <- terra::aggregate(e, by = field)
	e
}

# ---- the pipeline ------------------------------------------------------------
# Returns list(range = SpatVector with field 'eco' or NULL, locations,
# outside, isolated, extent_km, ecoregions). buffer / outliers: manual
# overrides of get_range() (defaults = the adaptive method; outliers = TRUE
# keeps isolated records)
.range_adaptive <- function(occ, eco, field, strategy = "balanced",
	buffer = NULL, outliers = FALSE) {
	c <- .RA$c[[strategy]]
	loc <- .ra_loc(occ)
	res <- list(range = NULL, locations = nrow(loc), outside = character(0),
		isolated = character(0), extent_km = 0, ecoregions = NULL)
	if (!nrow(loc)) return(res)
	eco <- .ra_prep(eco, field, loc)
	inside <- rowSums(terra::relate(terra::vect(loc, type = "points", crs = "epsg:4326"),
		eco, "intersects")) > 0
	res$outside <- .ra_key(loc[!inside, , drop = FALSE])
	loc <- loc[inside, , drop = FALSE]
	if (!nrow(loc)) return(res)
	iso <- if (isTRUE(outliers)) character(0) else .ra_isolated(loc, c)
	r <- .ra_core(loc[!.ra_key(loc) %in% iso, , drop = FALSE], eco, field, c, buffer)
	res$range <- r$range; res$isolated <- iso
	res$extent_km <- r$extent_km; res$ecoregions <- r$ecoregions
	res
}
