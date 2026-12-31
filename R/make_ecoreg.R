### =========================================================================
### make_ecoreg
### =========================================================================
#' Build Custom Ecoregions from Environmental Layers
#'
#' Cluster multi-layer environmental data to create a custom ecoregion map that
#' can be used directly in \code{get_range()}.
#'
#' @param env Raster stack. Can be any abiotic or biotic factors thought of
#' defining ecoregions boundaries. Accepted classes are
#' \code{SpatRaster}, \code{RasterBrick}, and \code{RasterStack}.
#' @param nclass Numeric. Number of environmental classes to create.
#' @param path Optional character. Directory where the output should be written.
#' Leave empty to return the result directly.
#' @param name Character. Output file name without extension when \code{path} is used.
#' @param format Output format. One of \code{"SpatVector"} (default),
#' \code{"sf"}, or \code{"SpatRaster"}. \code{"SpatRaster"} returns the
#' raw cluster raster instead of converting to polygons.
#' @param standardize Logical. Should each layer be rescaled to mean 0 and
#' standard deviation 1 before clustering? Default is \code{TRUE}, so that every
#' layer weighs equally whatever its unit (e.g. degrees, millimetres, pH).
#' @param verbose Logical. Should progress messages be printed? Default is
#' \code{TRUE}.
#' @param ... Additional arguments passed to \code{cluster::clara()}.
#' @details This function is useful when the packaged ecoregion layers are too
#' coarse for a study area or when a custom environmental regionalization is
#' needed. Clusters are created with the CLARA algorithm on the multivariate
#' environmental space represented by \code{env}. By default, layers are
#' standardized first; without it, layers with large values (e.g. precipitation
#' in mm) dominate the clustering.
#'
#' When \code{env} is projected (not longitude / latitude), the polygons
#' (\code{"SpatVector"} and \code{"sf"}) are converted to longitude / latitude
#' (WGS84, EPSG:4326) so that \code{get_range()} can use them; the
#' \code{"SpatRaster"} output keeps the projection of \code{env}, with one
#' layer named \code{"EcoRegion"}.
#' @return If \code{path == ""}, returns the generated raster or polygon object.
#' Otherwise, writes the output to disk as a GeoTIFF or Shapefile.
#' @references
#' Chauvier, Y., Zimmermann, N. E., Poggiato, G., Bystrova, D., Brun, P., &
#' Thuiller, W. (2021). Novel methods to correct for observer and sampling bias
#' in presence-only species distribution models. Global Ecology and
#' Biogeography, 30(11), 2312-2325. \doi{10.1111/geb.13383}
#'
#' Maechler, M., Rousseeuw, P., Struyf, A., Hubert, M., & Hornik, K. (2021).
#' cluster: Cluster Analysis Basics and Extensions. R package version 2.1.2.
#' \url{https://CRAN.R-project.org/package=cluster/}
#'
#' Reynolds, A. P., Richards, G., de la Iglesia, B., & Rayward-Smith, V. J.
#' (2006). Clustering rules: A comparison of partitioning and hierarchical
#' clustering algorithms. Journal of Mathematical Modelling and Algorithms,
#' 5(4), 475-504. \doi{10.1007/s10852-005-9022-1}
#'
#' Schubert, E., & Rousseeuw, P. J. (2019). Faster k-Medoids clustering:
#' Improving the PAM, CLARA, and CLARANS algorithms. In G. Amato, C. Gennaro,
#' V. Oria, & M. Radovanovi\enc{ć}{c} (Eds.), Similarity search and applications.
#' SISAP 2019. Lecture Notes in Computer Science (Vol. 11807, pp. 171-187).
#' Springer.
#' @seealso \code{\link{get_range}}() to build a range map using the
#' ecoregion layer produced here.
#' @example inst/examples/make_ecoreg_help.R
#' @importFrom terra rast nlyr writeRaster as.polygons vect buffer writeVector
#' @importFrom sf st_make_valid st_as_sf
#' @importFrom cluster clara
#' @importFrom stats complete.cases sd
#' @export
make_ecoreg <- function(env = NULL,
                          nclass = NULL,
                          path = "",
                          name = "",
                          format = c("SpatVector", "sf", "SpatRaster"),
                          standardize = TRUE,
                          verbose = TRUE,
                          ...) {
  
    ######################################################
    ### Stop messages
    ######################################################


    # General
    check_numeric(nclass, "nclass")
    check_character_vector(path, "path")
    check_character_vector(name, "name")
    check_logical(standardize, "standardize")
    check_logical(verbose, "verbose")
    format <- match.arg(format)

    # Output file: a name and an existing folder (checked before clustering)
    if (path != "") {
      if (!nzchar(trimws(name))) {
        stop("'name' must be given when 'path' is used (the output file name, ",
          "without extension).", call. = FALSE)
      }
      if (!dir.exists(path)) {
        stop("Folder given in 'path' does not exist: ", path, call. = FALSE)
      }
    }

    # env must be of a specific class
    if (!(class(env) %in% c("SpatRaster", "RasterBrick", "RasterStack"))){
      stop(
        paste(
          "'env' must be an object of class 'SpatRaster',",
          "'RasterBrick' or 'RasterStack'...!"
        )
      )
      
    } else if (is.null(env) || terra::nlyr(env) %in%1 ){
      stop("'env' must include more than one raster layer...!")
    }

    # Check ras input
    if(!(class(env) %in% c("SpatRaster"))) {
      env <- terra::rast(env)
    }

    # 'nclass' must be at least equal to '2'
    if (nclass <= 1 || is.null(nclass)){
      stop("'nclass' must be equal to 2 or more...!")
    }


    ######################################################
    ### Make ecoregions
    ######################################################


    # First info message
    if (isTRUE(verbose)) message("CLARA algorithm processing...")
  
    # Convert raster in the right CLARA format
    id.toReplace <- stats::complete.cases(env[])
    toClara <- env[][id.toReplace, , drop = FALSE]
    if (isTRUE(standardize)) {
      s.d <- apply(toClara, 2, stats::sd)
      s.d[!is.finite(s.d) | s.d == 0] <- 1
      toClara <- sweep(sweep(toClara, 2, colMeans(toClara), "-"), 2, s.d, "/")
    }

    # Run CLARA and assign results to right pixels
    blocks <- cluster::clara(toClara, nclass, ...)
    toNew.ras <- env[[1]]
    toNew.ras[][id.toReplace] <- blocks$clustering
    toNew.ras[][!id.toReplace] <- NA

    # Save in raster or polygon format
    if (format == "SpatRaster") names(toNew.ras) <- "EcoRegion"
    if (format == "SpatRaster" & path == "") {
      return(toNew.ras)

    } else if (format == "SpatRaster" & path != "") {
      terra::writeRaster(
        x = toNew.ras,
        filename = paste0(path ,"/", name, ".tif"),
        overwrite = TRUE,
        datatype = "INT4S",
        gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2")
      )

    } else {

      # Change raster into a shapefile
      topoly <- terra::as.polygons(toNew.ras, dissolve = TRUE)

      # For now, because get_range not yet compatible with Spatvect
      if (isTRUE(verbose)) message("Generating polygons...")
      names(topoly) <- "CLARA"
      topoly$EcoRegion <- as.character(seq_len(nrow(data.frame(topoly))))

      # Testing if polygons are valid and correct if not
      topoly <- terra::makeValid(topoly)
      topoly <- terra::buffer(topoly, width = 0)

      # Projected 'env': polygons back to longitude / latitude (WGS84), as
      # get_range() expects; nothing done without a CRS or when already lon/lat
      if (nzchar(terra::crs(env)) && !isTRUE(terra::is.lonlat(env))) {
        topoly <- terra::makeValid(terra::project(topoly, "EPSG:4326"))
      }
      
      if (format == "sf") {
        topoly <- sf::st_as_sf(topoly)
        if (path == "") {
          return(topoly)
        } else {
          sf::st_write(
            obj = topoly,
            dsn = file.path(path, paste0(name, ".shp")),
            layer = name,
            driver = "ESRI Shapefile",
            delete_layer = TRUE
            )
          }
      } else {
        if (path == "") {
          return(topoly)
        } else {
          terra::writeVector(
            x = topoly,
            filename = file.path(path, paste0(name, ".shp")),
            overwrite = TRUE,
            filetype = "ESRI Shapefile",
            layer = name
          )
        }
      }
    }
}
