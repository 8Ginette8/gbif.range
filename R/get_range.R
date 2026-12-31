### ==================================================================
### get_range
### ==================================================================
#' Create Species Range Maps from Occurrences and Ecoregions
#'
#' Estimate ecologically informed species ranges from occurrence data and an
#' ecoregion layer: records are grouped, isolated records are set aside, and
#' each occupied ecoregion receives the part of the range its records
#' support, clipped to the ecoregion.
#'
#' @param occ_coord \code{getGBIF} object returned by \code{get_gbif()} or a
#' \code{data.frame} containing the columns \code{decimalLongitude} and
#' \code{decimalLatitude} (numbers). Records with missing, infinite or
#' out-of-range coordinates (beyond +/-180 / +/-90) are removed and counted in
#' a message.
#' @param ecoreg Spatial ecoregion layer in WGS84. Accepted classes are
#' \code{SpatialPolygonsDataFrame}, \code{SpatVector}, and \code{sf}. This can
#' be a downloaded layer from \code{read_ecoreg()} or a custom layer created by
#' \code{make_ecoreg()}. A layer in another coordinate system is projected to
#' longitude / latitude; a layer without one is taken as longitude / latitude
#' when its coordinates fit, otherwise an error is given. The layer is used
#' as given; only the invalid
#' geometries of the ecoregions holding records are repaired
#' (\code{terra::makeValid()}), and ecoregions are merged by name. A polygon
#' without a name in \code{ecoreg_name} (\code{NA} or \code{""}) keeps its
#' records and is its own ecoregion, never merged with another, named
#' \code{"unnamed_<row>"} (its row in \code{ecoreg}). A message gives the
#' number of locations concerned. Tip: in \code{eco_hd_marine},
#' \code{"ECOREGION"} has no name in the open ocean, \code{"PROVINC"} has
#' names everywhere.
#' @param ecoreg_name Character. String naming the field in \code{ecoreg} that
#' defines ecoregion categories. For \code{eco_terra}, for example,
#' \code{"ECO_NAME"} is the most detailed level. When \code{ecoreg} comes from
#' \code{make_ecoreg()}, \code{"EcoRegion"} is used automatically.
#' @param strategy Character. How far the range may extend beyond the
#' records: \code{"balanced"} (default), \code{"strict"} or
#' \code{"inclusive"}. The three strategies set one factor \eqn{c} = 1.0
#' (strict), 1.6 (balanced) or 2.2 (inclusive) that scales every distance of
#' the method (see Details).
#' @param elevation Optional elevation / depth filter. \code{NULL} (default):
#' no filter (\code{FALSE} is the same). \code{TRUE}: ETOPO 2022 land elevation and ocean depth at ~2 km,
#' downloaded with \code{read_env("elevation")} (~210 MB; see
#' \code{?read_env} for where it is kept). Or a \code{SpatRaster}
#' in longitude / latitude with elevations in m (first layer used). The range
#' is clipped to the elevation band of its records (see Details). The
#' raster should cover the whole range: parts of the range outside it are
#' removed. The value is stored in \code{init.args}, so \code{cv_range()} and
#' \code{robustness_range()} refits use the same filter.
#' @param buffer Manual override (see Details). Default \code{NULL}.
#' @param outliers Logical. Should isolated records (outliers) be kept?
#' Default is \code{FALSE}: they are removed by the isolation rule (see
#' Details).
#' @param format Character. Output format for the range map. One of
#' \code{"SpatVector"} (default), \code{"sf"}, or \code{"SpatRaster"}.
#' \code{"SpatRaster"} rasterizes the range at the resolution set by
#' \code{res}.
#' @param res Numeric. Output resolution in degrees when \code{format = "SpatRaster"}.
#' Default is \code{0.1} (about 11.1 km at the equator). The achievable
#' resolution is constrained by the spatial precision of \code{ecoreg}. Must be
#' above 0 and at most 1. The grid has a whole number of cells per degree
#' (\code{1 / res} rounded), so e.g. \code{res = 0.3} gives 0.333.
#' @param verbose Logical. Should progress messages be printed?
#' In an interactive session, a line \code{running \\ 45\%} shows the share of
#' occupied ecoregions built; it is erased when done and never shown in scripts or
#' reports.
#' @param ... Not used. Arguments of gbif.range < 2.0.0 (\code{method},
#' \code{degrees_outlier}, \code{clust_pts_outlier}, \code{buff_width_point},
#' \code{buff_incrmt_pts_line}, \code{buff_width_polygon}, \code{dir_temp})
#' stop with a message (see "Reproducing older results").
#' @details
#' \strong{Method.} All distances are great-circle distances in km. Records
#' are reduced to unique locations (coordinates rounded to 4 decimals).
#' \eqn{L} is the species extent (twice the 90th percentile of the distances
#' to the records' centre); records are counted in cells of \eqn{L / 50} (at
#' least 1 km).
#'
#' 1. Records outside every ecoregion are set aside.
#'
#' 2. Isolation: locations linked by steps of at most 5% of \eqn{L} form a
#' group. A group of at most 3 locations whose nearest other record is
#' farther than \eqn{0.16 c L} is removed. In addition, locations linked by
#' steps of at most \eqn{0.16 c L} form clusters; a cluster (other than the
#' one with most locations) whose nearest other record is farther than
#' \eqn{0.5 L}, holding fewer than 1% of the locations and covering fewer
#' than 10 occupied cells, is removed: records far from the range and too few
#' to form a population of their own (e.g. zoo or misplaced records), even
#' when several such groups lie near each other. Both kinds are removed
#' farthest first, only from 10 occupied cells on, and at most 10% of the
#' cells.
#'
#' 3. Distance, per occupied ecoregion: the expected number of cells
#' \eqn{E} is the species' cell density times the ecoregion area. With at
#' least \eqn{E} occupied cells, the records' spacing is
#' \eqn{s = \sqrt{area / cells}}{s = sqrt(area / cells)}; with fewer
#' ("thin evidence"), \eqn{s = \sqrt{area / E}}{s = sqrt(area / E)}. The
#' buffer distance is \eqn{r = \max(c s, 0.07 c L)}{r = max(c s, 0.07 c L)}.
#'
#' 4. Fill: an ecoregion with enough evidence and at most \eqn{\pi c^2}
#' occupied cells is filled from its records up to
#' \eqn{\max((c - 1) L, r)}{max((c - 1) L, r)} (strict: \eqn{r}). Otherwise
#' each group of records becomes a convex hull (a line or a point for fewer
#' than 3 locations) buffered by \eqn{r}.
#'
#' 5. The buffers are clipped to the ecoregion. When the distance is at least
#' the ecoregion's span, or 10,000 km, the whole ecoregion is taken.
#'
#' A short summary of what was done is returned in \code{diagnostics} (see
#' Value).
#'
#' \strong{Manual overrides.} \code{buffer}: a distance in km used as the
#' buffer distance in every ecoregion instead of step 3, with no fill
#' (step 4); \code{NULL} (default) keeps the adaptive distance. \code{outliers
#' = TRUE} keeps isolated records (skips the isolation rule, step 2); records
#' outside the ecoregions are still set aside. For species whose GBIF records
#' come mostly from an introduced range, restrict the records to the native
#' range first, or use \code{outliers = TRUE}. Both overrides are stored in \code{init.args}, so
#' refits use them.
#'
#' \strong{Elevation filter} (\code{elevation}, off by default). The band is
#' the 0.5% to 99.5% quantiles of the elevation of the record locations,
#' widened by 100 m on both sides; with fewer than 20 locations, the minimum
#' and maximum are used instead; with fewer than 3 locations with an
#' elevation, nothing is done. The range is then clipped to the DEM cells
#' within the band, at the DEM's own resolution. The band uses the unique
#' locations kept for the range: inside the ecoregions and not removed as
#' isolated (all of them with \code{outliers = TRUE}). On ETOPO 2022, ocean cells carry depths
#' (negative values), so the filter acts as a depth filter for marine
#' species.
#'
#' \strong{Ecoregion layers.} Download-ready layers (\code{read_ecoreg()}):
#' \code{eco_terra} for terrestrial species, \code{eco_fresh} for freshwater
#' species, and \code{eco_hd_marine} (recommended) or \code{eco_marine} for
#' marine species. \code{eco_hd_marine} covers coastal ecoregions and the
#' open ocean (pelagic provinces). The range is built on its polygons that
#' are not clipped to the coast, so records on the shore are kept, and the
#' final range is then cut with the coast-clipped polygons of the same
#' dataset, so it holds no land; \code{read_ecoreg("eco_hd_marine")} provides
#' both and \code{get_range()} does this automatically (with a warning when a
#' layer with the \code{eco_hd_marine} fields comes without the coast-clipped
#' polygons, e.g. after conversion to \code{sf}). \code{eco_marine}
#' (coastal ecoregions only, no open ocean) remains available; its polygons
#' extend over land and the range is not cut to the sea.
#'
#' \strong{Reproducing older results.} The method of gbif.range < 2.0.0
#' (k-nearest-neighbour outliers in degrees, Gaussian-mixture / k-means
#' clusters, fixed buffers in degrees) was removed in 2.0.0. To reproduce
#' results of earlier versions, install gbif.range 1.9.2:
#' \code{remotes::install_version("gbif.range", "1.9.2")}.
#' @return An object of class \code{getRange} with the fields
#' \code{init.args}, containing the arguments and data used to build the map,
#' \code{rangeOutput}, containing the resulting \code{SpatVector},
#' \code{sf}, or \code{SpatRaster} object, and \code{diagnostics}: a short
#' summary of what was done, a list with \code{strategy}, \code{extent_km}
#' (\eqn{L}), the number of unique \code{locations}, the number of locations
#' set aside (\code{outside} the ecoregions) and removed as \code{isolated},
#' and \code{ecoregions}, a table with, per occupied ecoregion, the
#' \code{locations}, the distance used (\code{buffer_km}) and the
#' \code{type}: \code{"buffer"} (buffered record groups, step 4),
#' \code{"fill"} (filled from the records, step 4) or \code{"whole"} (the
#' whole ecoregion, step 5). Two more
#' entries appear only when used: \code{coast_cut_km2} (area removed by the
#' cut to the sea with \code{eco_hd_marine}) and \code{elevation} (the
#' \code{band} in m, the number of \code{locations} it was computed from,
#' the range area after filtering and the area removed (km2), and whether the
#' filter was \code{applied}). The manual overrides \code{buffer} and
#' \code{outliers} are in \code{init.args}.
#'
#' For \code{format = "SpatVector"} and \code{format = "sf"}, the range is
#' returned as \strong{one feature per occupied ecoregion} rather than a
#' single merged polygon. Features may be multipart where a species occupies
#' several disjoint patches of the same ecoregion; \code{terra::disagg()}
#' separates them. Because ecoregions do not overlap, the features do not
#' overlap either, so their areas are additive and
#' \code{sum(terra::expanse(x))} gives the total range size. Each feature
#' carries the \code{ecoreg_name} field it was clipped to plus a
#' \code{species} column. Use \code{merge_range()} to dissolve the features
#' into one polygon, or \code{format = "SpatRaster"} for a gridded range.
#' @references
#' Hagen, O., Vaterlaus, L., Albouy, C., Brown, A., Leugger, F., Onstein,
#' R. E., Novaes de Santana, C., Scotese, C. R., & Pellissier, L. (2019).
#' Mountain building, climate cooling and the richness of cold-adapted
#' plants in the Northern Hemisphere. Journal of Biogeography.
#' \doi{10.1111/jbi.13653}
#'
#' Lyu, L., Leugger, F., Hagen, O., Fopp, F., Boschman, L. M., Strijk, J. S.,
#' ... & Pellissier, L. (2022). An integrated high resolution mapping shows
#' congruent biodiversity patterns of Fagales and Pinales. New Phytologist,
#' 235(2), 759-772. \doi{10.1111/nph.18158}
#'
#' Olson, D. M., Dinerstein, E., Wikramanayake, E. D., Burgess, N. D.,
#' Powell, G. V. N., Underwood, E. C., D'Amico, J. A., Itoua, I.,
#' Strand, H. E., Morrison, J. C., Loucks, C. J., Allnutt, T. F.,
#' Ricketts, T. H., Kura, Y., Lamoreux, J. F., Wettengel, W. W., Hedao,
#' P., Kassem, K. R. (2001). Terrestrial ecoregions of the world: a new map
#' of life on Earth. BioScience, 51(11), 933-938.
#' \doi{10.1641/0006-3568(2001)051[0933:TEOTWA]2.0.CO;2}
#'
#' The Nature Conservancy (2009). Global Ecoregions, Major Habitat Types,
#' Biogeographical Realms and The Nature Conservancy Terrestrial Assessment
#' Units. GIS layers developed by The Nature Conservancy with multiple
#' partners, combined from Olson et al. (2001), Bailey 1995 and Wiken 1986.
#' Cambridge (UK): The Nature Conservancy.
#'
#' Spalding, M. D., Fox, H. E., Allen, G. R., Davidson, N., Ferda\enc{ñ}{n}a, Z. A.,
#' Finlayson, M., Halpern, B. S., Jorge, M. A., Lombana, A., Lourie, S. A.,
#' Martin, K. D., McManus, E., Molnar, J., Recchia, C. A., Robertson, J.
#' (2007). Marine Ecoregions of the World: A Bioregionalization of Coastal
#' and Shelf Areas. BioScience, 57(7), 573-583. \doi{10.1641/B570707}
#'
#' Spalding, M. D., Agostini, V. N., Rice, J., & Grant, S. M. (2012).
#' Pelagic provinces of the world: a biogeographic classification of the
#' world's surface pelagic waters. Ocean & Coastal Management, 60, 19-30.
#' \doi{10.1016/j.ocecoaman.2011.12.016}
#'
#' The Nature Conservancy (2012). Marine Ecoregions and Pelagic Provinces
#' of the World. GIS layers developed by The Nature Conservancy with multiple
#' partners, combined from Spalding et al. (2007) and Spalding et al. (2012).
#' Cambridge (UK): The Nature Conservancy.
#'
#' Abell, R., Thieme, M. L., Revenga, C., Bryer, M., Kottelat, M.,
#' Bogutskaya, N., Coad, B., Mandrak, N., Contreras Balderas, S., Bussing,
#' W., Stiassny, M. L. J., Skelton, P., Allen, G. R., Unmack, P., Naseka,
#' A., Ng, R., Sindorf, N., Robertson, J., Armijo, E., Higgins, J. V.,
#' Heibel, T. J., Wikramanayake, E., Olson, D., Lopez, H. L., Reis, R. E.,
#' Lundberg, J. G., Sabaj Perez, M. H., Petry, P. (2008). Freshwater
#' Ecoregions of the World: A New Map of Biogeographic Units for Freshwater
#' Biodiversity Conservation. BioScience, 58(5), 403-414.
#' \doi{10.1641/B580507}
#'
#' Hijmans, R. J. (2022). terra: Spatial Data Analysis. R package version
#' 1.6-7. \url{https://CRAN.R-project.org/package=terra}
#' @seealso \code{\link{read_ecoreg}}() and \code{\link{make_ecoreg}}() to
#' prepare the ecoregion layer used here; \code{\link{cv_range}}(),
#' \code{\link{robustness_range}}() and \code{\link{evaluate_range}}() to
#' evaluate the resulting range map; \code{\link{merge_range}}() to dissolve
#' the returned polygons into a single range polygon.
#' @example inst/examples/get_range_help.R
#' @importFrom methods is new
#' @importFrom terra vect intersect buffer makeValid aggregate rast disagg rasterize crop
#' @export
get_range <- function(occ_coord = NULL,
                      ecoreg = NULL,
                      ecoreg_name = NULL,
                      strategy = c("balanced", "strict", "inclusive"),
                      elevation = NULL,
                      buffer = NULL,
                      outliers = FALSE,
                      format = c("SpatVector", "sf", "SpatRaster"),
                      res = 0.1,
                      verbose = TRUE,
                      ...) {

  ######################################################
  ### Checks
  ######################################################

  # Arguments of gbif.range < 2.0.0
  dots <- names(list(...))
  .check_removed_range_args(dots)
  if (length(list(...))) {
    stop("unused argument(s): ", paste(if (is.null(dots)) "(unnamed)" else dots,
      collapse = ", "), call. = FALSE)
  }

  if (!is.character(strategy)) {
    stop("'strategy' (4th argument) must be \"balanced\", \"strict\" or ",
      "\"inclusive\". Old call by position? The outlier and buffer arguments of ",
      "gbif.range 1.9.2 were removed in 2.0.0 (see ?get_range, \"Reproducing ",
      "older results\").", call. = FALSE)
  }
  strategy <- match.arg(strategy)
  format <- match.arg(format)
  check_numeric(res, "res")
  if (length(res) != 1 || !is.finite(res) || res <= 0 || res > 1) {
    stop("'res' must be one cell size in degrees, above 0 and at most 1 ",
      "(e.g. 0.1).", call. = FALSE)
  }
  check_logical(verbose, "verbose")
  check_logical(outliers, "outliers")
  if (!is.null(buffer) && !(is.numeric(buffer) && length(buffer) == 1 &&
      is.finite(buffer) && buffer > 0)) {
    stop("'buffer' must be NULL (adaptive) or one positive distance in km.")
  }
  # elevation = FALSE: no filter, as NULL (also in the stored arguments)
  if (isFALSE(elevation)) elevation <- NULL
  if (!is.null(elevation) && !isTRUE(elevation) &&
      !inherits(elevation, "SpatRaster")) {
    stop("'elevation' must be NULL or FALSE (no filter), TRUE (ETOPO 2022 from ",
      "read_env(\"elevation\")) or a SpatRaster.")
  }

  spatial.class <- c("SpatialPolygonsDataFrame", "SpatialPolygons", "sf",
    "SpatVector")
  if (!class(ecoreg)[1] %in% spatial.class) {
    stop("Wrong 'ecoreg' class (not a spatial object)...")
  }
  ecoreg_in <- ecoreg
  # coast-clipped polygons attached by read_ecoreg("eco_hd_marine")
  coast <- attr(ecoreg, "coast_clipped")
  if (class(ecoreg)[1] %in% spatial.class[1:3]) {
    ecoreg <- terra::vect(ecoreg)
  }
  attr(ecoreg, "coast_clipped") <- NULL
  if (is.null(coast) && all(c("PROVINC", "TYPE") %in% names(ecoreg))) {
    warning("range not cut to the sea; use the layer returned by ",
      "read_ecoreg('eco_hd_marine')", call. = FALSE)
  }
  if (names(ecoreg)[1] %in% "CLARA") {
    ecoreg_name <- "EcoRegion"
  }
  if (is.null(ecoreg_name)) {
    stop("Name of the desired ecoregion level/category ('ecoreg_name' ",
      "parameter) is missing, please provide one...")
  }
  if (!ecoreg_name %in% names(ecoreg)) {
    stop("'ecoreg_name' (", ecoreg_name, ") is not a field of 'ecoreg'...")
  }
  if (!methods::is(occ_coord, "data.frame")) {
    stop("'occ_coord' is not a data.frame...")
  }
  if (!all(c("decimalLongitude", "decimalLatitude") %in% names(occ_coord))) {
    stop("Longitude/Latitude columns wrongly defined...")
  }

  # Coordinates: numbers; missing, infinite or out-of-range ones removed
  if (!is.numeric(occ_coord$decimalLongitude) ||
      !is.numeric(occ_coord$decimalLatitude)) {
    stop("'decimalLongitude' and 'decimalLatitude' must be numeric (not text).",
      call. = FALSE)
  }
  bad.xy <- !is.finite(occ_coord$decimalLongitude) |
    !is.finite(occ_coord$decimalLatitude) |
    abs(occ_coord$decimalLongitude) > 180 | abs(occ_coord$decimalLatitude) > 90
  if (any(bad.xy)) {
    if (verbose) {
      message(sum(bad.xy), " record(s) with missing or invalid coordinates ",
        "(NA, infinite, or beyond +/-180 / +/-90) removed.")
    }
    occ_coord <- occ_coord[!bad.xy, , drop = FALSE]
    if (!nrow(occ_coord)) stop("No record with valid coordinates.", call. = FALSE)
  }

  # Ecoregions in longitude / latitude, and a label for unnamed polygons
  ef <- .eco_fix(ecoreg, coast, ecoreg_name, verbose)
  ecoreg <- ef$eco; coast <- ef$coast
  if (length(ef$unnamed) && verbose) {
    pv <- terra::vect(.ra_loc(occ_coord), type = "points", crs = "epsg:4326")
    n.un <- sum(rowSums(terra::relate(pv, ecoreg[ef$unnamed], "intersects")) > 0)
    if (n.un) {
      lab <- ecoreg[[ecoreg_name]][[1]][ef$unnamed][
        rowSums(terra::relate(ecoreg[ef$unnamed], pv, "intersects")) > 0]
      message(n.un, " location(s) in ecoregion polygons without a name in '",
        ecoreg_name, "': each such polygon is kept as its own ecoregion (",
        paste(utils::head(lab, 3), collapse = ", "),
        if (length(lab) > 3) ", ..." , ").")
    }
  }
  sp.name <- unique(occ_coord$input_search)
  if (length(sp.name) > 1) {
    stop(paste(
      "More than one species in the input data.frame...",
      "gbif.range is meant to be used for one species at a time.",
      "Only consider multiple species (with a common ID) if they are",
      "closely related and share similar ecological characteristics."
    ))
  }
  if (verbose) {
    message("## Start of computation for species: ",
      if (length(sp.name)) sp.name else "(unnamed)", " ###")
  }

  ######################################################
  ### Range
  ######################################################

  # progress: share of occupied ecoregions built (total set in .ra_core())
  if (.progress_start("get_range", NA_real_, verbose)) {
    on.exit(.progress_end("get_range"), add = TRUE)
  }
  r <- .range_adaptive(occ_coord, ecoreg, ecoreg_name, strategy,
    buffer = buffer, outliers = outliers)
  .progress_end("get_range")
  if (verbose) {
    message(r$locations, " locations; ", length(r$outside),
      " outside the ecoregions; ", length(r$isolated), " isolated (removed); ",
      "extent ", round(r$extent_km), " km")
    if (!is.null(r$ecoregions)) {
      # same three types as diagnostics$ecoregions, each ecoregion once
      ty <- ifelse(grepl("whole", r$ecoregions$type), "whole", r$ecoregions$type)
      ty <- table(factor(ty, c("buffer", "fill", "whole")))
      ty <- ty[ty > 0]
      message(nrow(r$ecoregions), " occupied ecoregion(s): ",
        paste(names(ty), ty, sep = " = ", collapse = ", "),
        if (!is.null(buffer)) paste0(" (fixed buffer ", buffer, " km)") else "")
    }
  }
  if (is.null(r$range) || nrow(r$range) == 0) {
    stop("No occurrences within ecoregions. Empty range...")
  }
  shp.species <- r$range
  names(shp.species) <- ecoreg_name
  shp.species$species <- if (length(sp.name)) sp.name else NA_character_

  # Cut to the sea (eco_hd_marine: built on the polygons not clipped to the
  # coast, cut with the coast-clipped ones)
  coast.cut <- NULL
  if (!is.null(coast)) {
    cc <- .coast_cut(shp.species, coast, verbose)
    shp.species <- cc$range; coast.cut <- cc$removed_km2
  }

  # Elevation / depth band, from the locations kept (inside the ecoregions,
  # not removed as isolated): it follows the strategy and 'outliers'
  elev.info <- NULL
  if (!is.null(elevation)) {
    loc.kept <- .ra_loc(occ_coord)
    loc.kept <- loc.kept[!.ra_key(loc.kept) %in% c(r$outside, r$isolated), ,
      drop = FALSE]
    ef <- .elev_filter(shp.species, loc.kept, elevation, verbose)
    shp.species <- ef$range; elev.info <- ef$info
  }

  shp.species <- .range_format(shp.species, format, res,
    if (length(sp.name)) sp.name else "range", verbose)

  if (verbose) {
    message("## End of computation for species: ",
      if (length(sp.name)) sp.name else "(unnamed)", " ###")
  }

  result <- getRange$new()
  result$init.args <- list(occ_coord = occ_coord,
                           ecoreg = ecoreg_in,
                           ecoreg_name = ecoreg_name,
                           strategy = strategy,
                           elevation = elevation,
                           buffer = buffer,
                           outliers = outliers,
                           format = format,
                           res = res)
  result$rangeOutput <- shp.species
  # Short summary of what was done; the full internal values stay in
  # .range_adaptive(). coast_cut_km2 and elevation only when used.
  eco.tab <- r$ecoregions
  if (!is.null(eco.tab)) {
    eco.tab <- data.frame(ecoregion = eco.tab$ecoregion,
      locations = eco.tab$locations, buffer_km = eco.tab$dist_km,
      type = ifelse(grepl("whole", eco.tab$type), "whole", eco.tab$type),
      stringsAsFactors = FALSE)
  }
  diag <- list(strategy = strategy, extent_km = r$extent_km,
    locations = r$locations, outside = length(r$outside),
    isolated = length(r$isolated), ecoregions = eco.tab)
  if (!is.null(coast.cut)) diag$coast_cut_km2 <- coast.cut
  if (!is.null(elev.info)) diag$elevation <- elev.info
  result$diagnostics <- diag
  return(result)
}

# SpatVector range -> requested format
.range_format <- function(shp, format, res, layer_name, verbose = FALSE) {
  if (format == "SpatRaster") {
    res.use <- 1 / res
    ras.res <- if (round(res.use) <= 1) terra::rast() else
      terra::rast(terra::disagg(terra::rast(), res.use))
    ras <- terra::rasterize(shp, ras.res)
    # a range smaller than one cell: never an empty raster
    if (is.na(terra::global(ras, "max", na.rm = TRUE)[1, 1])) {
      ras <- terra::rasterize(shp, ras.res, touches = TRUE)
      if (verbose) {
        message("The range covers no cell centre at res = ", res, ": cells ",
          "touched by the range are kept.")
      }
    }
    shp <- terra::crop(ras, shp)
    names(shp) <- layer_name
  } else if (format == "sf") {
    shp <- sf::st_as_sf(shp)
  }
  shp
}

# Cut the range (one row per ecoregion) with coast-clipped polygons; rows
# keep their order and attributes. Returns list(range, removed_km2).
# Done one piece at a time (each coast polygon checked and repaired as in
# .ra_repair(), then each ecoregion cut by the coast polygons it touches), so
# that the progress line can follow this long step; same result as one
# intersect() of the whole range.
.coast_cut <- function(range, coast, verbose = FALSE) {
  if (!inherits(coast, "SpatVector")) coast <- terra::vect(coast)
  box <- terra::as.polygons(terra::ext(range), crs = terra::crs(coast))
  cl <- coast[rowSums(terra::relate(coast, box, "intersects")) > 0, 1]
  if (!nrow(cl)) {
    warning("The range does not reach the coast-clipped polygons: not cut to ",
      "the sea.", call. = FALSE)
    return(list(range = range, removed_km2 = 0))
  }
  f <- names(range)[1]
  # progress: coast polygons checked + ecoregions cut
  if (isTRUE(verbose)) message("Cutting the range to the sea...")
  if (.progress_start("get_range", nrow(cl) + nrow(range), verbose)) {
    on.exit(.progress_end("get_range"), add = TRUE)
  }
  # repair only the invalid polygons, original order kept (as .ra_repair())
  bad <- logical(nrow(cl))
  for (i in seq_len(nrow(cl))) {
    bad[i] <- !terra::is.valid(cl[i])
    .progress_tick("get_range")
  }
  if (any(bad)) {
    fixed <- lapply(which(bad), function(i) terra::makeValid(cl[i]))
    cl <- if (all(bad)) do.call(rbind, fixed) else
      rbind(cl[!bad], do.call(rbind, fixed))[order(c(which(!bad), which(bad)))]
  }
  terra::values(cl) <- NULL  # terra >= 1.9.62 renames fields shared by both layers in intersect()
  a0 <- sum(.ra_area(range))
  r <- range[, f]
  hit <- terra::relate(r, cl, "intersects")
  pieces <- list()
  for (i in seq_len(nrow(r))) {
    k <- which(hit[i, ])
    if (length(k)) {
      y <- terra::intersect(r[i], cl[k])
      if (nrow(y)) pieces[[length(pieces) + 1]] <- terra::aggregate(y, by = f)[, f]
    }
    .progress_tick("get_range")
  }
  .progress_end("get_range")
  if (!length(pieces)) {
    warning("No part of the range lies at sea: not cut to the sea.", call. = FALSE)
    return(list(range = range, removed_km2 = 0))
  }
  x <- do.call(rbind, pieces)
  x <- x[order(match(x[[f]][[1]], range[[f]][[1]]))]
  for (v in setdiff(names(range), f)) x[[v]] <- range[[v]][[1]][match(x[[f]][[1]], range[[f]][[1]])]
  removed <- a0 - sum(.ra_area(x))
  list(range = x, removed_km2 = removed)
}

# Stop on get_range() arguments removed in 2.0.0 (also checked once by
# species_csvs_to_ranges() before its per-species loop)
.check_removed_range_args <- function(dots) {
  removed <- c("method", "degrees_outlier", "clust_pts_outlier",
    "buff_width_point", "buff_incrmt_pts_line", "buff_width_polygon", "dir_temp")
  if (any(dots %in% removed)) {
    stop("'", paste(dots[dots %in% removed], collapse = "', '"), "' ",
      if (sum(dots %in% removed) > 1) "were" else "was",
      " removed in gbif.range 2.0.0; to reproduce results of earlier versions, ",
      "install gbif.range 1.9.2: remotes::install_version('gbif.range', '1.9.2')",
      call. = FALSE)
  }
  invisible(NULL)
}

# Ecoregion layer (SpatVector) and its coast-clipped polygons, ready for the
# range: projected to longitude / latitude when in another CRS (no CRS:
# assumed lon/lat if the coordinates fit, else an error), and polygons
# without a name in 'field' (NA or "") labelled one by one "unnamed_<row>"
# (row in the layer as given, so refits use the same labels). Returns
# list(eco, coast, unnamed).
.eco_fix <- function(eco, coast, field, verbose = TRUE) {
  ll <- function(v, what) {
    if (is.null(v)) return(v)
    if (!inherits(v, "SpatVector")) v <- terra::vect(v)
    if (!nzchar(terra::crs(v))) {
      e <- as.vector(terra::ext(v))
      if (all(abs(e[1:2]) <= 180.0001) && all(abs(e[3:4]) <= 90.0001)) {
        if (verbose) {
          message("'", what, "' has no coordinate system: longitude / ",
            "latitude (WGS84) assumed.")
        }
        terra::crs(v) <- "EPSG:4326"
      } else {
        stop("'", what, "' has no coordinate system and its coordinates are not ",
          "longitude / latitude: set its CRS (terra::crs(x) <- ...).", call. = FALSE)
      }
    } else if (!isTRUE(terra::is.lonlat(v))) {
      if (verbose) message("'", what, "' projected to longitude / latitude (WGS84).")
      v <- terra::project(v, "EPSG:4326")
    }
    v
  }
  eco <- ll(eco, "ecoreg")
  coast <- ll(coast, "ecoreg")
  nm <- as.character(eco[[field]][[1]])
  un <- which(is.na(nm) | !nzchar(trimws(nm)))
  if (length(un)) {
    lab <- paste0("unnamed_", un)
    # never merged with each other or with a named ecoregion
    clash <- lab %in% nm[-un] | duplicated(lab) | duplicated(lab, fromLast = TRUE)
    lab[clash] <- paste0(lab[clash], "_", un[clash])
    nm[un] <- lab
    eco[[field]] <- nm
  }
  list(eco = eco, coast = coast, unnamed = un)
}
