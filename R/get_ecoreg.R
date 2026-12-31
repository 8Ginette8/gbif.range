#' Metadata for Downloadable Ecoregion Layers
#'
#' A named list describing the ecoregion layers that can be downloaded with
#' \code{get_ecoreg()}. Each element is itself a list with character
#' fields: \code{filename} (the local save name), \code{link} (the download
#' URL), \code{description} (a short label) and, when the archive holds
#' several shapefiles, \code{shp} (the one to read) and \code{coast} (the
#' coast-clipped one used to cut ranges to the sea).
#'
#' @format A list with each element containing:
#' \describe{
#'   \item{filename}{The name to save the downloaded file as.}
#'   \item{link}{The URL to download the file.}
#'   \item{description}{A short description of the file.}
#'   \item{shp}{Optional. Name of the shapefile to read when the archive
#'   holds several.}
#'   \item{coast}{Optional. Name of the coast-clipped shapefile of the same
#'   archive, attached by \code{read_ecoreg()} and used by
#'   \code{get_range()} to cut ranges to the sea.}
#' }
#' @return A named list of length 4, one element per available ecoregion
#' dataset, with the fields described in \code{Format}.
#' @docType data
#' @seealso \code{\link{get_ecoreg}}() to download the datasets listed here,
#' and \code{\link{read_ecoreg}}() to load one directly.
#' @examples
#' ecoreg_list
#' @export
ecoreg_list <- list(
  list(
    filename = "eco_terra",
    link = paste0(
      "https://www.arcgis.com/sharing/rest/content/items/",
      "b1636d640ede4d6ca8f5e369f2dc368b/data"
      ),
    description = "Terrestrial Ecoregions of the World"
  ),
  list(
    filename = "eco_fresh",
    link = paste0(
      "https://www.arcgis.com/sharing/rest/content/items/",
      "41aa8662254f43699e792fa194d7b3bb/data"
      ),
    description = "Freshwater Ecoregions of the World"
  ),
  list(
    filename = "eco_marine",
    link = paste0(
      "https://www.arcgis.com/sharing/rest/content/items/",
      "903c3ae05b264c00a3b5e58a4561b7e6/data"
      ),
    description = "Marine Ecoregions of the World (coastal, no open ocean)"
  ),
  list(
    filename = "eco_hd_marine",
    link = paste0(
      "https://datadownload-production.s3.amazonaws.com/",
      "WCMC036_MEOW_PPOW_2007_2012_v1.zip"
      ),
    description = paste(
      "High Definition Marine Ecoregions and Pelagic",
      "Provinces of the World (2007, 2012)"
      ),
    # ranges are built on the polygons not clipped to the coast (shore
    # records kept) and cut with the coast-clipped ones (no land)
    shp = "WCMC-036-MEOW-PPOW-2007-2012-NoCoast.shp",
    coast = "WCMC-036-MEOW-PPOW-2007-2012.shp"
  )
)

# Path of the shapefile of a downloaded ecoregion layer, or character(0).
# FIX 2.0.0: shapefiles in sub-folders are found (eco_hd_marine unzips into
# nested folders and holds two shapefiles; 1.9.2 found none, downloaded the
# layer again on every call and returned NULL).
.ecoreg_shp <- function(save_dir, ecoreg_name, which = "shp") {
  shp <- list.files(file.path(save_dir, ecoreg_name), pattern = "\\.shp$",
    full.names = TRUE, recursive = TRUE)
  entry <- Filter(function(x) identical(x$filename, ecoreg_name), ecoreg_list)
  if (which == "coast") {
    if (length(entry) != 1 || is.null(entry[[1]]$coast)) return(character(0))
    return(shp[basename(shp) == entry[[1]]$coast][seq_len(min(1, sum(basename(shp) == entry[[1]]$coast)))])
  }
  if (length(shp) > 1 && length(entry) == 1 && !is.null(entry[[1]]$shp)) {
    shp <- shp[basename(shp) == entry[[1]]$shp]
  }
  shp[seq_len(min(1, length(shp)))]
}


#' Get Save Directory
#'
#' Determine the directory used to store downloaded ecoregion data.
#'
#' @param save_dir Optional character. Directory where downloaded files should be stored.
#' If \code{NULL} (the default), the directory is resolved in this order:
#' (1) the \code{gbif.range.save_dir} R option, (2) the
#' \code{GBIF_RANGE_SAVE_DIR} environment variable, (3) \code{tempdir()}.
#' No files are written outside \code{tempdir()} unless the user has
#' explicitly configured a persistent location via one of these two settings.
#' @return A character string giving the target directory.
#' @noRd
get_save_dir <- function(save_dir = NULL) {
  if (is.null(save_dir)) {
    save_dir <- getOption("gbif.range.save_dir")   # (1)
  }
  if (is.null(save_dir)) {
    env_dir <- Sys.getenv("GBIF_RANGE_SAVE_DIR", unset = "")
    if (nzchar(env_dir)) save_dir <- env_dir       # (2)
  }
  if (is.null(save_dir)) {
    save_dir <- tempdir()                          # (3)
  }
  return(save_dir)
}


#' Download Ecoregion Layers
#'
#' Download one or more ecoregion datasets listed in \code{ecoreg_list()} and
#' unpack them into a local directory.
#'
#' @param ecoreg_name Character. Use \code{"all"} to download every
#' dataset, or supply a single file name listed in \code{ecoreg_list}.
#' @param save_dir Character. Directory where the downloaded zip files and extracted
#' shapefiles should be stored. Defaults to \code{tempdir()} unless the
#' \code{gbif.range.save_dir} option or \code{GBIF_RANGE_SAVE_DIR} environment
#' variable is set, in which case that location is used instead.
#' @return \code{NULL}. Files are downloaded and unpacked for side effects.
#' @seealso \code{\link{ecoreg_list}} for the list of available datasets, and
#' \code{\link{read_ecoreg}}() to download and load a layer in one step.
#' @examples
#' \donttest{
#' # Download one of the ecoregion datasets listed in ecoreg_list
#' get_ecoreg(ecoreg_name = "eco_marine", save_dir = tempdir())
#' }
#' @export
get_ecoreg <- function(ecoreg_name = "all", save_dir = NULL) {
  save_dir <- get_save_dir(save_dir)
  
  # Ensure the directory exists
  if (!dir.exists(save_dir)) {
    dir.create(save_dir, recursive = TRUE)
  }
  
  # Check if ecoreg_name exists in ecoreg_list
  data_list <- ecoreg_list
  
  if (ecoreg_name != "all") {
    # If ecoreg_name does not exist, error
    va1 <- vapply(data_list, function(x) x$filename, character(1))
    if (!ecoreg_name %in% va1) {
      stop("Ecoregion '", ecoreg_name, "' not found. Available ecoregions are: ",
        paste(va1, collapse = ", "), call. = FALSE)
    }
    va2 <- vapply(data_list, function(x) x$filename, character(1))
    data_list <- data_list[va2 == ecoreg_name]
  } else {
    message(
      "Downloading all listed ecoregions to ", save_dir, ": ",
      paste(vapply(data_list, function(x) x$filename, character(1)),
        collapse = ", ")
    )
  }
  
  # Large archives (eco_hd_marine ~180 MB): R's default timeout is 60 s
  old_timeout <- getOption("timeout")
  on.exit(options(timeout = old_timeout), add = TRUE)
  options(timeout = max(1200, old_timeout))

  # Download each file
  for (data in data_list) {
    url <- data$link
    destfile <- file.path(save_dir, paste0(data$filename, ".zip"))

    # Download the file
    message("Downloading ", data$filename,
      if (!is.null(data$description)) paste0(" (", data$description, ")"), "...")
    download_ok <- tryCatch({
      utils::download.file(url, destfile, mode = "wb")
      TRUE
    }, error = function(e) {
      message(
        paste("Failed to download:", data$filename, "\nError:", e$message)
      )
      FALSE
    })

    if (!isTRUE(download_ok) || !file.exists(destfile)) {
      next
    }

    # Unzip to folder named after filename. A damaged or non-zip file: say so,
    # remove it and what this call unpacked (never files already there), go on
    exdir <- file.path(save_dir, data$filename)
    existed <- dir.exists(exdir)
    before <- if (existed) {
      list.files(exdir, recursive = TRUE, full.names = TRUE, all.files = TRUE)
    } else character(0)
    unzip_ok <- tryCatch({
      zip::unzip(destfile, exdir = exdir)
      TRUE
    }, error = function(e) {
      message("Failed to unzip: ", data$filename,
        " (damaged download or not a zip file)\nError: ", conditionMessage(e))
      FALSE
    })
    if (!isTRUE(unzip_ok)) {
      file.remove(destfile)
      if (!existed) {
        unlink(exdir, recursive = TRUE)
      } else {
        unlink(setdiff(list.files(exdir, recursive = TRUE, full.names = TRUE,
          all.files = TRUE), before))
      }
      next
    }
    # Remove the zip file
    file.remove(destfile)
    message(data$filename, " saved in ", file.path(save_dir, data$filename))
  }
}


#' Check for a Local Ecoregion Layer and Download It if Needed
#'
#' Check whether a target ecoregion directory exists and contains at least one
#' shapefile. If not, download the dataset with \code{get_ecoreg()}.
#'
#' @param ecoreg_name Character. File name of the ecoregion dataset to check. See
#' \code{ecoreg_list} for valid values.
#' @param save_dir Character. Directory where downloaded files should be stored.
#' Defaults to \code{tempdir()} unless the \code{gbif.range.save_dir} option or
#' \code{GBIF_RANGE_SAVE_DIR} environment variable is set, in which case that
#' location is used instead.
#' @return \code{NULL}. The function downloads data only when required.
#' @seealso \code{\link{get_ecoreg}}() to force a download, and
#' \code{\link{read_ecoreg}}() which calls this function internally before
#' loading the layer.
#' @examples
#' \donttest{
#' check_and_get_ecoreg("eco_terra", save_dir = tempdir())
#' }
#' @export
check_and_get_ecoreg <- function(ecoreg_name = "eco_terra", save_dir = NULL) {
  save_dir <- get_save_dir(save_dir)
  
  # Check if directory exists and contains at least one .shp file
  if (length(.ecoreg_shp(save_dir, ecoreg_name)) == 0) {
    message(ecoreg_name, " not found in ", save_dir, ": downloading it")
    get_ecoreg(ecoreg_name, save_dir)

    # get_ecoreg() reports download and unzip failures but does not raise them,
    # so confirm the layer is really present. Without this the failure surfaces
    # later as an unrelated error from terra::vect() on an empty path.
    if (length(.ecoreg_shp(save_dir, ecoreg_name)) == 0) {
      message(
        "Could not obtain '", ecoreg_name, "'. The download or extraction ",
        "failed, or the remote source is currently unavailable. Try again ",
        "later, or download the layer manually and point 'save_dir' at it."
      )
      return(invisible(NULL))
    }
  }
}


#' Read an Ecoregion Layer
#' 
#' Load one of the packaged ecoregion datasets listed in \code{ecoreg_list()}.
#' If the requested data are not available locally, they are downloaded first.
#'
#' @param ecoreg_name Character. File name of the ecoregion dataset to load. See
#' \code{ecoreg_list} for available options.
#' @param save_dir Character. Directory where the downloaded files are stored.
#' Defaults to \code{tempdir()} unless the \code{gbif.range.save_dir} option or
#' \code{GBIF_RANGE_SAVE_DIR} environment variable is set, in which case that
#' location is used instead.
#' @param format \code{"SpatVector"} (default) or
#' \code{"sf"}.
#' @details Four datasets are currently available:
#'
#' (1) \code{eco_terra} for terrestrial species, based on The Nature
#' Conservancy version adapted from Olson et al. (2001). Levels
#' (\code{ecoreg_name} in \code{get_range()}): \code{"ECO_NAME"},
#' \code{"WWF_MHTNAM"}, \code{"WWF_REALM2"}.
#' 
#' (2) \code{eco_marine} for coastal marine species (no open ocean), based on
#' Spalding et al. (2007, 2012). Levels: \code{"ECOREGION"}, \code{"PROVINCE"}, \code{"REALM"}.
#' 
#' (3) \code{eco_hd_marine} (recommended for marine species): marine
#' ecoregions (Spalding et al. 2007) plus pelagic provinces (Spalding et al.
#' 2012), so it covers the open ocean. Levels: \code{"ECOREGION"},
#' \code{"PROVINC"}, \code{"REALM"}. \code{"ECOREGION"} is empty for the 37
#' pelagic provinces (\code{TYPE = "PPOW"}): with \code{ecoreg_name = "ECOREGION"},
#' \code{get_range()} keeps their records and names each one
#' \code{"unnamed_<row>"} (use \code{"PROVINC"} for named open-ocean
#' provinces). The archive holds two versions,
#' and \code{read_ecoreg()} provides both: it returns the polygons that are
#' not clipped to the coast (coastal ecoregions extend over land, so records
#' on the shore fall inside), with the coast-clipped polygons attached as
#' \code{attr(x, "coast_clipped")}. \code{get_range()} builds the range on
#' the first and cuts the final range with the second, so the range holds no
#' land. In a test on 160 marine species (IUCN maps, balanced), this kept
#' nearly all records (0.2% outside vs 15% with the coast-clipped polygons
#' alone) and raised TSS from 0.36 to 0.41.
#'
#' \code{eco_marine} (coastal ecoregions only, no open ocean) remains
#' available; its polygons extend over land and ranges built on it are not cut
#' to the sea.
#' 
#' (4) \code{eco_fresh} for freshwater species, based on Abell et al. (2008).
#' Level: \code{"ECOREGION"}.
#'
#' Layers are returned as published, without repairing invalid geometries;
#' \code{get_range()} repairs only the ecoregions it uses.
#' @return An ecoregion layer as a \code{SpatVector} or \code{sf} object,
#' depending on \code{format}; for \code{eco_hd_marine}, with the
#' coast-clipped polygons in \code{attr(x, "coast_clipped")} (see Details).
#' @references
#' Olson, D. M., Dinerstein, E., Wikramanayake, E. D., Burgess, N. D.,
#' Powell, G. V. N., Underwood, E. C., D'Amico, J. A., Itoua, I.,
#' Strand, H. E., Morrison, J. C., Loucks, C. J., Allnutt, T. F.,
#' Ricketts, T. H., Kura, Y., Lamoreux, J. F., Wettengel, W. W., Hedao,
#' P., Kassem, K. R. 2001. Terrestrial ecoregions of the world: a new map
#' of life on Earth. BioScience 51(11):933-938.
#' \doi{10.1641/0006-3568(2001)051[0933:TEOTWA]2.0.CO;2}
#' 
#' The Nature Conservancy (2009). Global Ecoregions, Major Habitat Types,
#' Biogeographical Realms and The Nature Conservancy Terrestrial Assessment
#' Units. GIS layers developed by The Nature Conservancy with multiple partners,
#' combined from Olson et al. (2001), Bailey 1995 and Wiken 1986. Cambridge
#' (UK): The Nature Conservancy.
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
#' @seealso \code{\link{ecoreg_list}} for the list of available datasets,
#' \code{\link{get_ecoreg}}() to force a fresh download, and
#' \code{\link{check_and_get_ecoreg}}() for the underlying download check.
#' @examples
#' \donttest{
#' shp_eco_terra <- read_ecoreg("eco_terra", save_dir = tempdir())
#' terra::plot(shp_eco_terra)
#' }
#' @export
read_ecoreg <- function(ecoreg_name = "eco_terra",
                        save_dir = NULL,
                        format = "SpatVector") {
    # Check the format before any download
    if (!(is.character(format) && length(format) == 1 &&
        format %in% c("SpatVector", "sf"))) {
      stop("'format' must be \"SpatVector\" or \"sf\".", call. = FALSE)
    }
    save_dir <- get_save_dir(save_dir)
  
    # check and if non existing get ecoreg
    check_and_get_ecoreg(ecoreg_name, save_dir)

    # Load the shapefile
    shp_path <- .ecoreg_shp(save_dir, ecoreg_name)

    # Fail gracefully when the layer could not be obtained: an unreachable
    # remote source must not raise an error (CRAN policy on internet resources)
    if (length(shp_path) == 0) {
      message(
        "No shapefile found for '", ecoreg_name, "' in ", save_dir, ". ",
        "The layer could not be downloaded, most likely because the remote ",
        "source is unavailable. Returning NULL."
      )
      return(invisible(NULL))
    }

    shp <- terra::vect(shp_path)

    # Coast-clipped polygons of the same archive (eco_hd_marine), used by
    # get_range() to cut ranges to the sea
    coast_path <- .ecoreg_shp(save_dir, ecoreg_name, which = "coast")
    coast <- if (length(coast_path)) terra::vect(coast_path) else NULL

    # SHP case
    if (format == "sf") {
     shp <- sf::st_as_sf(shp)
    }
    if (!is.null(coast)) attr(shp, "coast_clipped") <- coast
    
    return(shp)
}
