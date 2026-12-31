#' Metadata for Downloadable Environmental Layers
#'
#' A named list describing the global environmental layers that can be loaded
#' with \code{read_env()}. Eight layers share one ~5 km grid (2.5 arc-minutes,
#' land only) and are meant for building custom ecoregions with
#' \code{make_ecoreg()}; the elevation layer (~2 km, land and sea) is meant for
#' the elevation-band filter.
#'
#' @format A named list. Each element has the fields \code{file} (file name in
#' the release), \code{group} (\code{"climate"}, \code{"soil"},
#' \code{"vegetation"}, \code{"human"} or \code{"elevation"}), \code{description},
#' \code{unit} (unit after rescaling), \code{scale} (factor applied to the stored
#' integers to obtain \code{unit}) and \code{source}.
#' @return A named list of length 9.
#' @seealso \code{\link{read_env}}() to download and load the layers.
#' @examples
#' names(env_list)
#' env_list$bio1
#' @export
env_list <- list(
  bio1 = list(file = "gbifrange_bio1_5km.tif", group = "climate",
              description = "Mean annual temperature", unit = "degrees C",
              scale = 0.1, source = "CHELSA V2.1 (Karger et al. 2017), CC BY 4.0"),
  bio12 = list(file = "gbifrange_bio12_5km.tif", group = "climate",
               description = "Annual precipitation", unit = "mm",
               scale = 1, source = "CHELSA V2.1 (Karger et al. 2017), CC BY 4.0"),
  bio4 = list(file = "gbifrange_bio4_5km.tif", group = "climate",
              description = "Temperature seasonality (SD of monthly means)",
              unit = "degrees C", scale = 0.01,
              source = "CHELSA V2.1 (Karger et al. 2017), CC BY 4.0"),
  bio15 = list(file = "gbifrange_bio15_5km.tif", group = "climate",
               description = "Precipitation seasonality (coefficient of variation)",
               unit = "%", scale = 1,
               source = "CHELSA V2.1 (Karger et al. 2017), CC BY 4.0"),
  ph = list(file = "gbifrange_ph_0_60_5km.tif", group = "soil",
            description = "Soil pH (H2O), mean 0-60 cm", unit = "pH",
            scale = 0.1, source = "SoilGrids 2.0 (Poggio et al. 2021), CC BY 4.0"),
  sand = list(file = "gbifrange_sand_0_60_5km.tif", group = "soil",
              description = "Soil sand content, mean 0-60 cm", unit = "%",
              scale = 0.1, source = "SoilGrids 2.0 (Poggio et al. 2021), CC BY 4.0"),
  fapar = list(file = "gbifrange_fapar_5km.tif", group = "vegetation",
               description = "Potential natural vegetation fAPAR, annual mean",
               unit = "fraction", scale = 0.001,
               source = "Hacklaender et al. (2024), CC BY 4.0"),
  hfp = list(file = "gbifrange_hfp_5km.tif", group = "human",
             description = "Human Footprint (2024)", unit = "index (0-50)",
             scale = 0.1, source = "Mu et al. (2022), CC BY 4.0"),
  elevation = list(file = "gbifrange_elev_2km.tif", group = "elevation",
                   description = "Land elevation and ocean depth (~2 km)",
                   unit = "m", scale = 1,
                   source = "ETOPO 2022 (NOAA NCEI), public domain")
)


#' Read Global Environmental Layers
#'
#' Load ready-made global environmental layers, for example to build custom
#' ecoregions with \code{make_ecoreg()}. Layers are downloaded from the
#' gbif.range GitHub release (3 to 11 MB each; elevation ~210 MB) into
#' \code{save_dir}; later calls read them from disk. With the default
#' \code{tempdir()}, files are kept for the current R session only: set
#' \code{save_dir} (or \code{options(gbif.range.save_dir = )}) to keep them.
#'
#' @param layers Character. Layer names from \code{names(env_list)}
#' (\code{"bio1"}, \code{"bio12"}, \code{"bio4"}, \code{"bio15"}, \code{"ph"},
#' \code{"sand"}, \code{"fapar"}, \code{"hfp"}, \code{"elevation"}) and/or group
#' names (\code{"climate"}, \code{"soil"}, \code{"vegetation"}, \code{"human"},
#' \code{"elevation"}). Default is \code{"climate"} (bio1, bio12, bio4, bio15).
#' \code{"elevation"} lies on a different grid and must be requested alone.
#' @param extent Optional. Area to keep: a \code{SpatExtent}, a numeric vector
#' \code{c(xmin, xmax, ymin, ymax)} in degrees, or any object with an extent
#' (\code{SpatVector}, \code{SpatRaster}, \code{sf}, \code{sf::st_bbox()});
#' objects in another projection are converted to longitude / latitude first.
#' Checked before any download. Default \code{NULL} keeps the whole world.
#' @param real_units Logical. Layers are stored as integers to keep files small.
#' If \code{TRUE} (default), values are converted to the units listed in
#' \code{env_list} (e.g. degrees C instead of degrees C x 10). This has no effect
#' on \code{make_ecoreg()}, which standardizes layers by default.
#' @param save_dir Character. Directory where downloaded files are stored.
#' Defaults to \code{tempdir()} unless the \code{gbif.range.save_dir} option or
#' \code{GBIF_RANGE_SAVE_DIR} environment variable is set.
#' @details Climate, soil, vegetation and human footprint layers share one
#' global grid of 2.5 arc-minutes (~5 km), land only. Soil, vegetation and human
#' footprint have no values on ice sheets, large lakes and Antarctica, so cells
#' there are dropped by \code{make_ecoreg()} when these layers are used.
#'
#' The human footprint describes current human pressure: include it only to
#' delineate ecoregions of today's landscape, not natural ranges.
#'
#' The elevation layer is ETOPO 2022 at its native 1 arc-minute (~2 km), with
#' land elevation and ocean depth, for the elevation-band filter.
#'
#' Please cite the original sources (see \code{env_list} and the references).
#' @return A \code{SpatRaster} with one layer per requested variable, or
#' \code{NULL} (with a message) if a layer could not be downloaded.
#' @references
#' Karger, D. N., Conrad, O., Boehner, J., Kawohl, T., Kreft, H., Soria-Auza,
#' R. W., Zimmermann, N. E., Linder, H. P., & Kessler, M. (2017). Climatologies
#' at high resolution for the earth's land surface areas. Scientific Data, 4,
#' 170122. \doi{10.1038/sdata.2017.122}
#'
#' Poggio, L., de Sousa, L. M., Batjes, N. H., Heuvelink, G. B. M., Kempen, B.,
#' Ribeiro, E., & Rossiter, D. (2021). SoilGrids 2.0: producing soil information
#' for the globe with quantified spatial uncertainty. SOIL, 7, 217-240.
#' \doi{10.5194/soil-7-217-2021}
#'
#' Hacklaender, J., Parente, L., Ho, Y.-F., Hengl, T., Simoes, R., Consoli, D.,
#' Sahin, M., Tian, X., Jung, M., Herold, M., Duveiller, G., Weynants, M., &
#' Wheeler, I. (2024). Land potential assessment and trend-analysis using
#' 2000-2021 FAPAR monthly time-series at 250 m spatial resolution. PeerJ, 12,
#' e16972. \doi{10.7717/peerj.16972}
#'
#' Mu, H., Li, X., Wen, Y., Huang, J., Du, P., Su, W., Miao, S., & Geng, M.
#' (2022). A global record of annual terrestrial Human Footprint dataset from
#' 2000 to 2018. Scientific Data, 9, 176. \doi{10.1038/s41597-022-01284-8}
#'
#' NOAA National Centers for Environmental Information (2022). ETOPO 2022 15
#' Arc-Second Global Relief Model. \doi{10.25921/fd45-gt74}
#' @seealso \code{\link{env_list}} for the available layers, and
#' \code{\link{make_ecoreg}}() to build custom ecoregions from them.
#' @examples
#' \donttest{
#' # Climate layers for Australia, then 60 custom ecoregions
#' env <- read_env("climate", extent = c(112, 155, -45, -9), save_dir = tempdir())
#' if (!is.null(env)) {
#'   eco <- make_ecoreg(env, nclass = 60)
#' }
#' }
#' @export
read_env <- function(layers = "climate",
                     extent = NULL,
                     real_units = TRUE,
                     save_dir = NULL) {

  check_logical(real_units, "real_units")
  # Area to keep, in degrees: checked before any download
  e <- .env_extent(extent)

  save_dir <- get_save_dir(save_dir)
  if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)

  # Resolve group names into layer names
  if (!is.character(layers) || length(layers) == 0) {
    stop("'layers' must be a character vector of layer or group names.")
  }
  groups <- vapply(env_list, function(x) x$group, character(1))
  bad <- layers[!layers %in% c(names(env_list), groups)]
  if (length(bad)) {
    stop(
      "Unknown layer or group: ", paste(bad, collapse = ", "), ". Available layers: ",
      paste(names(env_list), collapse = ", "), ". Groups: ",
      paste(unique(groups), collapse = ", "), "."
    )
  }
  sel <- unique(unlist(lapply(layers, function(l) {
    if (l %in% names(env_list)) l else names(env_list)[groups == l]
  })))
  if ("elevation" %in% sel && length(sel) > 1) {
    stop("'elevation' lies on a different (~2 km) grid: request it alone.")
  }

  # Download missing files (fail gracefully: CRAN policy on internet resources)
  base_url <- getOption(
    "gbif.range.env_url",
    "https://github.com/8Ginette8/gbif.range/releases/download/env-layers-v1.0/"
  )
  old_timeout <- getOption("timeout")
  on.exit(options(timeout = old_timeout), add = TRUE)
  options(timeout = max(1200, old_timeout))

  paths <- file.path(save_dir, vapply(env_list[sel], function(x) x$file, character(1)))
  if (!all(file.exists(paths)) &&
      identical(normalizePath(save_dir, mustWork = FALSE),
        normalizePath(tempdir(), mustWork = FALSE))) {
    message("Files downloaded to tempdir() are kept for this R session only; ",
      "set 'save_dir' (or options(gbif.range.save_dir = <folder>)) to keep them.")
  }
  for (i in seq_along(sel)) {
    if (file.exists(paths[i])) next
    message("Downloading ", sel[i], " (", env_list[[sel[i]]]$description, ", ",
      if (sel[i] == "elevation") "~210 MB" else "3 to 11 MB", ") to ", save_dir)
    tmp <- paste0(paths[i], ".part")
    ok <- tryCatch({
      utils::download.file(paste0(base_url, env_list[[sel[i]]]$file), tmp,
                           mode = "wb")
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (isTRUE(ok) && file.exists(tmp) && file.size(tmp) > 0) {
      file.rename(tmp, paths[i])
    } else {
      if (file.exists(tmp)) file.remove(tmp)
      message(
        "Could not download '", sel[i], "'. The remote source may be ",
        "unavailable; try again later. Returning NULL."
      )
      return(invisible(NULL))
    }
  }

  # Load, crop, rescale
  r <- terra::rast(paths)
  names(r) <- sel
  if (!is.null(e)) r <- terra::crop(r, e)
  if (isTRUE(real_units)) {
    sc <- vapply(env_list[sel], function(x) x$scale, numeric(1))
    if (any(sc != 1)) r <- r * sc
  }
  return(r)
}

# 'extent' -> SpatExtent in degrees (NULL for the whole world). Spatial
# objects in another projection are converted to longitude / latitude first.
.env_extent <- function(extent) {
  if (is.null(extent)) return(NULL)
  bad <- function() stop("'extent' must be c(xmin, xmax, ymin, ymax) in degrees ",
    "or a spatial object.", call. = FALSE)
  to_ll <- function(e, crs) {
    if (nzchar(crs) && !isTRUE(terra::is.lonlat(crs))) {
      e <- terra::ext(terra::project(terra::as.polygons(e, crs = crs), "EPSG:4326"))
    }
    e
  }
  e <- tryCatch({
    if (inherits(extent, c("Raster", "RasterLayer", "RasterStack", "RasterBrick"))) {
      extent <- terra::rast(extent)
    }
    if (inherits(extent, "sf") || inherits(extent, "sfc")) extent <- terra::vect(extent)
    if (inherits(extent, "bbox")) {
      crs <- sf::st_crs(extent)
      extent <- terra::ext(as.numeric(extent[c("xmin", "xmax", "ymin", "ymax")]))
      if (!is.na(crs)) extent <- to_ll(extent, crs$wkt)
      extent
    } else if (inherits(extent, c("SpatVector", "SpatRaster"))) {
      to_ll(terra::ext(extent), terra::crs(extent))
    } else if (is.numeric(extent)) {
      if (length(extent) != 4 || !all(is.finite(extent)) ||
          extent[1] >= extent[2] || extent[3] >= extent[4]) bad()
      terra::ext(extent)
    } else {
      terra::ext(extent)        # SpatExtent, raster Extent
    }
  }, error = function(err) bad())
  v <- as.vector(e)
  if (!all(is.finite(v)) || v[1] >= v[2] || v[3] >= v[4] ||
      v[2] <= -180 || v[1] >= 180 || v[4] <= -90 || v[3] >= 90) bad()
  e
}
