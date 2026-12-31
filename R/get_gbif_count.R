### =========================================================================
### get_gbif_count
### =========================================================================
#' Count GBIF Occurrences Before Downloading Data
#'
#' Query GBIF and return the number of available records for a taxon using the
#' same name-matching logic as \code{get_gbif()}, but without downloading the
#' occurrence table.
#' 
#' @param sp_name Character. String with the species name. Scientific names at
#' genus-species level are expected; fuzzy matching is available when
#' \code{search = FALSE}.
#' @param search Logical. If \code{TRUE} (default), use a strict GBIF backbone
#' search and keep only species-, subspecies-, or variety-level matches. If
#' \code{FALSE}, use a more permissive search and optionally rely on
#' \code{rank}, \code{phylum}, \code{class}, \code{order}, and
#' \code{family} to resolve ambiguous matches.
#' @param rank Character. String giving the preferred rank to keep:
#' \code{"SPECIES"}, \code{"SUBSPECIES"}, or \code{"VARIETY"}. When
#' \code{NULL}, rank priority is inferred from \code{sp_name}.
#' @param phylum Optional character. Phylum used to disambiguate alternative GBIF matches.
#' Particularly useful for hemihomonyms.
#' @param class Optional character. Class used to disambiguate alternative GBIF matches.
#' @param order Optional character. Order used to disambiguate alternative GBIF matches.
#' @param family Optional character. Family used to disambiguate alternative GBIF matches.
#' @param conf_match Numeric. Confidence threshold between 0 and 100 for the
#' GBIF backbone match. Default is \code{80}.
#' @param geo Spatial object. Used to restrict the query extent. Accepted classes
#' are \code{Extent}, \code{SpatExtent}, \code{SpatialPolygons},
#' \code{SpatialPolygonsDataFrame}, \code{SpatVector}, and \code{sf}. The
#' default \code{NULL} queries the whole globe. Only the bounding box of
#' \code{geo} is used (as in \code{get_gbif()}).
#' @param has_xy Logical. If \code{TRUE} (default), count only records with
#' coordinates. If \code{FALSE}, count only records without coordinates. If
#' \code{NULL}, count all records.
#' @param spatial_issue Logical. If \code{FALSE} (default), count only records
#' without geospatial issues. If \code{TRUE}, count only records with
#' geospatial issues. If \code{NULL}, count all records.
#' @param verbose Logical. Should the formatted summary be printed to the
#' console? Default is \code{TRUE}.
#' @details The function mirrors the taxonomic matching strategy used by
#' \code{get_gbif()}, then reports both the total number of GBIF records and
#' the number retained after applying the chosen filters.
#' @return A numeric vector of length two giving the total number of GBIF
#' records and the number retained by the requested filters. If
#' \code{verbose = TRUE}, a formatted summary is also printed to the console.
#' @references
#' Chamberlain, S., Oldoni, D., & Waller, J. (2022). rgbif: interface to the
#' global biodiversity information facility API. \doi{10.5281/zenodo.6023735}
#' @seealso \code{\link{get_gbif}}() to download the occurrence records
#' counted by this function.
#' @example inst/examples/get_gbif_count_help.R
#' @importFrom terra ext vect
#' @importFrom rgbif name_backbone occ_count
#' @export
get_gbif_count <- function(sp_name = NULL,
					search = TRUE,
					rank = NULL,
					phylum = NULL,
					class = NULL,
					order = NULL,
					family = NULL,
					conf_match = 80,
					geo = NULL,
					has_xy = TRUE,
					spatial_issue = FALSE,
					verbose = TRUE) {

	######################################################
	### Stop messages
	######################################################


	# General
	check_character_vector(sp_name, "sp_name")
	if (length(sp_name) > 1) {
		stop("Give one species name at a time in 'sp_name' (", length(sp_name),
			" given); loop over the names for several species.", call. = FALSE)
	}
	check_logical(search, "search")
	check_numeric(conf_match, "conf_match")
	check_logical(verbose, "verbose")

	# Geo class
	spatial.class <- c("Extent", "SpatExtent", "SpatialPolygon", "SpatialPolygons",
		"SpatialPolygonDataframe", "SpatialPolygonsDataFrame", "SpatVector", "sf")
	if (!is.null(geo)) {
		if (!class(geo)[1] %in% spatial.class) {
			stop("Wrong 'geo' class (not a spatial object)...")
		}
	}


	######################################################
	### Backbone harmonization and N records (as get_gbif())
	######################################################


	sp.key <- tryCatch(.gbif_match_taxon(sp_name, search = search, rank = rank,
		phylum = phylum, class = class, order = order, family = family,
		conf_match = conf_match, verbose = verbose),
		gbif_name_error = function(e) {
			message("GBIF name matching failed for '", sp_name, "' (",
				conditionMessage(e), "). Check the connection and try again later.")
			NULL
		})
	if (is.null(sp.key)) return(NULL)

	if (!is.null(geo) && isTRUE(all.equal(geo, terra::ext()))) geo <- NULL
	geo <- .gbif_geo(geo)
	counts <- .gbif_counts(sp.key, has_xy, spatial_issue, geo$wkt)
	if (isTRUE(verbose)) {
		.gbif_print_counts(counts, has_xy, spatial_issue, geo$wkt)
	}

	# Cancel request if n == 0
	if (counts[["kept"]] == 0) {
		if (isTRUE(verbose)) message("No species records found...")
		return(NULL)
	}
	unname(counts)
}
