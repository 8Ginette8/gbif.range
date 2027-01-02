### =========================================================================
### get_gbif
### =========================================================================
#' Download and Filter GBIF Occurrences for Spatial Analyses
#'
#' Downloads occurrence records from GBIF for a focal taxon, resolving the
#' input name against the GBIF backbone taxonomy and querying by accepted
#' taxon key — thereby capturing records linked to synonyms and infra-specific
#' taxa (subspecies, varieties) in the same way as the GBIF website. Four
#' retrieval methods are available: \code{method = "search"} (occurrence
#' search, up to 80,000 records, no GBIF account needed),
#' \code{method = "download"} (any number of records; needs a GBIF account and
#' returns a citable DOI), \code{method = "grid"} (one point per occupied
#' ~10 km cell, for very large queries at coarse grain), and
#' \code{method = "auto"} (default), which picks one of these from the number
#' of records and the study \code{grain}. A series of filters can be applied to
#' clean records for spatial analyses and range mapping.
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
#' @param phylum Optional character. Phylum used to disambiguate alternative
#' GBIF matches. Particularly useful for hemihomonyms.
#' @param class Optional character. Class used to disambiguate alternative GBIF matches.
#' @param order Optional character. Order used to disambiguate alternative GBIF matches.
#' @param family Optional character. Family used to disambiguate alternative GBIF matches.
#' @param conf_match Numeric. Confidence threshold between 0 and 100 for the
#' GBIF backbone match. Default is \code{80}.
#' @param geo Spatial object. Used to restrict the query extent. Accepted classes
#' are \code{Extent}, \code{SpatExtent}, \code{SpatialPolygons},
#' \code{SpatialPolygonsDataFrame}, \code{SpatVector}, and \code{sf}. The
#' default \code{NULL} queries the whole globe. Only the bounding box of
#' \code{geo} is used, for every method (as in earlier versions): records are
#' counted and retrieved within the box, and records outside a polygon are not
#' removed. To keep only records inside a polygon, clip the output yourself,
#' e.g. with \code{terra::is.related()}.
#' @param has_xy Logical. If \code{TRUE} (default), keep only records with
#' coordinates. If \code{FALSE}, keep only records without coordinates. If
#' \code{NULL}, keep all records.
#' @param spatial_issue Logical. If \code{FALSE} (default), keep only records
#' without geospatial issues. If \code{TRUE}, keep only records with
#' geospatial issues. If \code{NULL}, keep all records.
#' @param grain Numeric. Study grain in kilometers. Default is \code{100}. The
#' value is used to filter records by \code{coordinateUncertaintyInMeters} and
#' by the number of reported coordinate decimals.
#' @param duplicates Logical. Should duplicate records be kept? Default is
#' \code{FALSE}.
#' @param absences Logical. Should absence records be kept? Default is
#' \code{FALSE}.
#' @param basis Character. Vector of accepted \code{basisOfRecord} values.
#' Default excludes specimen-based records (e.g. herbarium sheets, museum
#' specimens) and records of unknown basis. See \strong{Details} for
#' the full list of accepted values, and a note on why \code{"MATERIAL_SAMPLE"}
#' can be misleading.
#' @param establishment Character. Vector of accepted
#' \code{degreeOfEstablishment} values. Default keeps native and broadly
#' established records; records lacking this field are always kept
#' regardless of the selected values. See \strong{Details} for the full
#' list of accepted values.
#' @param add_infos Optional character. Additional GBIF occurrence fields to
#' append to the default output columns. See \strong{Details} for the
#' default columns and where to find all available GBIF field names.
#' @param time_period Numeric. Year range to retain. Default is
#' \code{c(1000, 3000)}. Records with missing years are kept.
#' @param identic_xy Logical. Should records with identical longitude-latitude
#' pairs be kept? Default is \code{FALSE}.
#' @param wConverted_xy Logical. Should records that appear to be incorrectly
#' converted from degree-minute notation be kept? Default is \code{TRUE}. If
#' \code{FALSE}, an approximate version of
#' \code{CoordinateCleaner::cd_ddmm()} is applied.
#' @param centroids Logical. Should records located on raster centroids be
#' kept? Default is \code{FALSE}. If \code{FALSE},
#' \code{CoordinateCleaner::cd_round()} is used.
#' @param ntries Numeric. Number of download attempts before giving up after
#' GBIF or \code{rgbif} errors. Default is \code{10}.
#' @param error_skip Logical. If \code{TRUE}, return an empty result with a
#' warning (shown whatever \code{verbose}) when a GBIF request still fails
#' after \code{ntries} attempts. If \code{FALSE}, stop with the same message.
#' @param occ_samp Removed in 2.0.0 (it kept the first records of each tile,
#' not a random sample). Giving it stops with a message; use
#' \code{method = "grid"} for species with many records.
#' @param should_use_occ_download Removed in 2.0.0. Giving it stops with a
#' message; use \code{method = "download"} instead of \code{TRUE}.
#' @param occ_download_user Character. GBIF username, needed when the method
#' is \code{"download"}. If \code{NULL}, the environment variable
#' \code{GBIF_USER} is used.
#' @param occ_download_pwd Character. GBIF password (or \code{GBIF_PWD}).
#' @param occ_download_email Character. GBIF email address (or
#' \code{GBIF_EMAIL}).
#' @param verbose Logical. Should progress messages be printed? Default is
#' \code{TRUE}. In an interactive session, a line \code{running \\ 45\%} shows the share of
#' records received (search) or of map tiles received (grid); it is erased
#' when done and never shown in scripts or reports.
#' @param method Character. Retrieval method: \code{"auto"} (default),
#' \code{"search"}, \code{"download"} or \code{"grid"}. See \strong{Methods}.
#' @param ... Additional arguments passed to \code{CoordinateCleaner::cd_round()}
#' (e.g. \code{T1}, \code{test}); any other name stops with an error.
#' @details
#' The function follows the same taxonomic matching logic used by the GBIF
#' website. Internally, the input name is first resolved against the GBIF
#' backbone taxonomy. If the matched name is a synonym, the download uses the
#' corresponding accepted GBIF taxon key rather than the synonym key itself.
#'
#' Querying by accepted taxon key means that occurrence records linked to
#' infra-specific taxa (subspecies, varieties) under that accepted name are
#' also retrieved, mirroring GBIF website behaviour. The \code{acceptedTaxonKey}
#' and \code{scientificName} columns in the output therefore reflect the
#' original GBIF record-level assignment and may refer to a subspecies or
#' variety rather than the species-level input name. Use
#' \code{get_status(children = TRUE)} beforehand to inspect which
#' infra-specific keys fall under the queried taxon concept.
#'
#' The output preserves the original GBIF taxonomic fields for each record
#' rather than rewriting them to a single accepted name. In particular,
#' \code{scientificName} stores the record-level GBIF name, while
#' \code{acceptedScientificName}, \code{acceptedTaxonKey}, and
#' \code{taxonomicStatus} reflect the harmonized taxon concept used for the
#' query.
#'
#' \strong{basis}: available values (old and new GBIF vocabulary) are
#' \code{"OBSERVATION"}, \code{"HUMAN_OBSERVATION"},
#' \code{"MACHINE_OBSERVATION"}, \code{"MATERIAL_CITATION"},
#' \code{"MATERIAL_SAMPLE"}, \code{"PRESERVED_SPECIMEN"},
#' \code{"FOSSIL_SPECIMEN"}, \code{"LIVING_SPECIMEN"}, \code{"LITERATURE"},
#' \code{"UNKNOWN"}, and \code{"OCCURRENCE"}. The default setting removes
#' specimen-based records and records of unknown basis. See
#' (\href{https://docs.gbif.org/course-data-use/en/basis-of-record.html}{here})
#' for a description of each category.
#'
#' Records linked to non-taxonomic backbone entries (e.g., BOLD barcode
#' sequences) are typically registered under \code{basisOfRecord = "MATERIAL_SAMPLE"}.
#' These sequence-based, bulk, or environmental DNA (eDNA) records may
#' reflect the physical collection site rather than the precise microhabitat. 
#' However, this spatial imprecision is not critical as the  package is aimed
#' to operate at macro-ecological scales where local site-level offsets do not
#' alter the broader range estimations.
#' 
#' \strong{establishment}: available \code{degreeOfEstablishment} values are
#' \code{"native"}, \code{"casual"}, \code{"released"}, \code{"reproducing"},
#' \code{"established"}, \code{"colonising"}, \code{"invasive"},
#' \code{"widespreadInvasive"}, \code{"spreading"}, \code{"naturalized"},
#' \code{"managed"}, \code{"captive"}, \code{"cultivated"},
#' \code{"unestablished"}, and \code{"failing"}. The default keeps native
#' and free-living (casual to naturalized) records; records with no
#' \code{degreeOfEstablishment} information are always kept regardless of
#' the selected values. See
#' (\href{https://dwc.tdwg.org/list/#dwc_degreeOfEstablishment}{here}) for a
#' description of each category. With \code{method = "download"}, this
#' filter is applied by GBIF in the download request (same rule:
#' selected values or no value), because the download format has no
#' \code{degreeOfEstablishment} column; the \code{filter_log} therefore
#' shows 0 records removed at the establishment step.
#'
#' \strong{add_infos}: the default output always includes \code{"taxonKey"},
#' \code{"scientificName"}, \code{"acceptedTaxonKey"},
#' \code{"acceptedScientificName"}, \code{"individualCount"},
#' \code{"decimalLatitude"}, \code{"decimalLongitude"}, \code{"basisOfRecord"},
#' \code{"coordinateUncertaintyInMeters"}, \code{"countryCode"},
#' \code{"country"}, \code{"year"}, \code{"datasetKey"},
#' \code{"institutionCode"}, \code{"publishingOrgKey"},
#' \code{"taxonomicStatus"}, \code{"taxonRank"}, and
#' \code{"degreeOfEstablishment"}. Any additional field name accepted by the
#' GBIF occurrence API can be requested via \code{add_infos}; see the full
#' list (\href{https://www.gbif.org/developer/occurrence}{here}). With
#' \code{method = "download"}, \code{"acceptedScientificName"},
#' \code{"acceptedTaxonKey"}, \code{"country"}, \code{"taxonomicStatus"}
#' and \code{"degreeOfEstablishment"} are \code{NA}: GBIF's download format
#' (SIMPLE_CSV) does not include them. The same holds for any \code{add_infos}
#' field that SIMPLE_CSV does not include (e.g. \code{"habitat"}).
#'
#' \strong{Methods}:
#'
#' - \code{"search"}: records from the GBIF occurrence search API. Above
#' 10,000 records, the query is split into spatial windows of at most 10,000
#' records each, built from the species' GBIF density map (one request). The
#' map only counts records with coordinates and without geospatial issues, so
#' it is used only with the defaults \code{has_xy = TRUE} and
#' \code{spatial_issue = FALSE} and when \pkg{protolite} is installed;
#' otherwise the windows are found with repeated \code{occ_count()} calls, as in
#' earlier versions (slower). With \code{has_xy} not \code{TRUE} the query is
#' not split (records without coordinates lie in no window) and is paged whole,
#' which is slower for many records. Two pages are requested at a time, and one at a time after GBIF answers "too many
#' requests". Search is limited to 80,000 records, to keep it reasonably
#' fast: above that, use \code{"grid"} or \code{"download"}. All filters apply.
#' - \code{"download"}: one GBIF download (\code{rgbif::occ_download()}).
#' Needs a GBIF account; the download key and DOI are kept as attributes and
#' returned by \code{get_doi()}. All filters apply.
#' - \code{"grid"}: one point per occupied ~10 km cell of the GBIF density map
#' (zoom 3), with the number of records in column \code{n}. Only the taxon,
#' \code{basis}, \code{time_period} and \code{geo} are applied (by GBIF;
#' with \code{time_period}, records without a year are left out, unlike
#' \code{"search"} and \code{"download"}, which keep them);
#' record-level filters (e.g. \code{duplicates}, \code{centroids},
#' coordinate uncertainty) cannot apply, and a warning names those changed
#' from their default. Contributing datasets are kept in
#' \code{attr(x, "datasets")} for \code{get_doi()}. Needs the \pkg{protolite}
#' package. At fine grain, a cell may hold records only precise to 10 km or
#' more: use \code{"download"} there.
#' - \code{"auto"}: records are counted within the \code{geo} box. With
#' \code{grain} \eqn{\ge}{>=} 10 km, \code{"search"} up to 10,000 records and
#' \code{"grid"} above; with \code{grain} < 10 km, \code{"search"} up to 80,000
#' records and \code{"download"} above (with no GBIF account, the function
#' stops with a message, or returns an empty result if
#' \code{error_skip = TRUE}). If \pkg{protolite} is not installed,
#' \code{"search"} is used instead of \code{"grid"} up to 80,000 records, with
#' a message (slower; above 80,000 records the function asks to install it).
#' With \code{has_xy} not \code{TRUE}, records without coordinates cannot be
#' gridded or split by area: \code{"search"} up to 80,000 records and
#' \code{"download"} above, at any grain. The chosen method is printed and
#' stored in \code{attr(x, "method")}.
#' Why: search is fast for a few thousand records but slow for many. At a
#' grain of 10 km or more, ~10 km cells are as fine as the study needs, so
#' grid gives the same range in seconds. Below 10 km, cells are too coarse, so
#' the records themselves are needed, and download is the fastest way to get
#' many of them.
#'
#' Post-download filtering can remove records outside the study extent,
#' duplicated coordinates, absences, unwanted bases of record, records with low
#' spatial precision, suspicious coordinate conversions, and raster-centroid
#' records. The \code{grain} argument controls both coordinate-uncertainty
#' filtering and the minimum number of coordinate decimals that must be
#' reported.
#'
#' Decimal filtering follows these thresholds:\cr
#' - if 110 km > \code{grain} \eqn{\ge}{>=} 11 km, coordinates with at least
#' 1 decimal are kept\cr
#' - if 11 km > \code{grain} \eqn{\ge}{>=} 1100 m, coordinates with at least
#' 2 decimals are kept\cr
#' - if 1100 m > \code{grain} \eqn{\ge}{>=} 110 m, coordinates with at least
#' 3 decimals are kept\cr
#' - if 110 m > \code{grain} \eqn{\ge}{>=} 11 m, coordinates with at least
#' 4 decimals are kept\cr
#' - if 11 m > \code{grain} \eqn{\ge}{>=} 1.1 m, coordinates with at least
#' 5 decimals are kept
#' @return A \code{getGBIF} object (a data.frame subclass) containing the
#' requested occurrence data (for \code{"grid"}: \code{input_search},
#' \code{decimalLongitude}, \code{decimalLatitude} and \code{n}). Attributes:
#' \code{method} (the method used), \code{filter_log} (rows removed at each
#' filtering step), \code{no_xy} (records without coordinates),
#' \code{datasets} (grid: contributing datasets and their record counts),
#' \code{download_key} and \code{download_doi} (download).
#'
#' Taxonomic harmonization is reflected in the output columns rather than by
#' replacing all names with a single accepted label. In particular,
#' \code{scientificName} stores the record-level GBIF name, whereas
#' \code{acceptedScientificName}, \code{acceptedTaxonKey}, and
#' \code{taxonomicStatus} expose the accepted GBIF interpretation used by the
#' query.
#' @references
#' Chauvier, Y., Thuiller, W., Brun, P., Lavergne, S., Descombes, P., Karger,
#' D. N., ... & Zimmermann, N. E. (2021). Influence of climate, soil, and
#' land cover on plant species distribution in the European Alps. Ecological
#' Monographs, 91(2), e01433. \doi{10.1002/ecm.1433}
#'
#' Chamberlain, S., Oldoni, D., & Waller, J. (2022). rgbif: interface to the
#' global biodiversity information facility API. \doi{10.5281/zenodo.6023735}
#'
#' Zizka, A., Silvestro, D., Andermann, T., Azevedo, J., Duarte Ritter, C.,
#' Edler, D., ... & Antonelli, A. (2019). CoordinateCleaner: Standardized
#' cleaning of occurrence records from biological collection databases.
#' Methods in Ecology and Evolution, 10(5), 744-751.
#' \doi{10.1111/2041-210X.13152}
#'
#' Hijmans, R. J. (2022). terra: Spatial Data Analysis. R package version
#' 1.6-7. \url{https://CRAN.R-project.org/package=terra}
#' @seealso \code{\link{get_status}}() to inspect the accepted name and synonym
#' mapping returned by GBIF; the \pkg{rgbif} package for more general GBIF
#' retrieval workflows; and the \pkg{CoordinateCleaner} package for more
#' extensive occurrence cleaning.
#' @example inst/examples/get_gbif_help.R
#' @importFrom terra ext vect
#' @importFrom rgbif name_backbone occ_count
#' @importFrom CoordinateCleaner cd_ddmm cd_round
#' @importFrom stats na.omit
#' @export
get_gbif <- function(sp_name = NULL,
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
					grain = 100,
					duplicates = FALSE,
					absences = FALSE,
					basis =  c("OBSERVATION",
						"HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "OCCURRENCE",
						"MATERIAL_CITATION", "MATERIAL_SAMPLE", "LITERATURE"),
					establishment = c('native','casual','released','reproducing',
						'established','colonising','invasive','widespreadInvasive',
						'spreading','naturalized'),
					add_infos = NULL,
					time_period = c(1000,3000),
					identic_xy = FALSE,
					wConverted_xy = TRUE,
					centroids = FALSE,
					ntries = 10,
					error_skip = TRUE,
					occ_samp = NULL,
					should_use_occ_download = NULL,
					occ_download_user = NULL,
					occ_download_pwd = NULL,
					occ_download_email = NULL,
					verbose = TRUE,
					method = c("auto", "search", "download", "grid"),
					...) {

	######################################################
	### Stop messages
	######################################################

	# Arguments in '...' go to CoordinateCleaner::cd_round(): anything else
	# (e.g. a misspelled argument name) stops here, instead of being ignored
	.gbif_check_dots(names(substitute(list(...)))[-1])

	# Removed arguments (stops kept for 2.0.x, to be dropped in 2.1)
	if (!is.null(occ_samp)) {
		stop("'occ_samp' was removed in gbif.range 2.0.0 (it kept the first records of ",
			"each tile, not a sample). Use method = 'grid' for species with many ",
			"records.", call. = FALSE)
	}
	if (!is.null(should_use_occ_download)) {
		stop("'should_use_occ_download' was removed in gbif.range 2.0.0. Use ",
			"method = 'download' (instead of TRUE) or method = 'search' (instead of ",
			"FALSE).", call. = FALSE)
	}
	method <- match.arg(method)

	# GBIF's "too many requests" waits are reported only when verbose
	old.quiet <- options(gbif.range.quiet = !isTRUE(verbose))
	on.exit(options(old.quiet), add = TRUE)

	# General
	check_character_vector(sp_name, "sp_name")
	if (length(sp_name) > 1) {
		stop("Give one species name at a time in 'sp_name' (", length(sp_name),
			" given); loop over the names for several species.", call. = FALSE)
	}
	check_logical(search, "search")
	check_numeric(conf_match, "conf_match")
	check_numeric(grain, "grain")
	check_logical(duplicates, "duplicates")
	check_logical(absences, "absences")
	check_character_vector(establishment, "establishment")
	check_numeric_range(time_period, "time_period", 2)
	check_logical(identic_xy, "identic_xy")
	check_logical(wConverted_xy, "wConverted_xy")
	check_logical(centroids, "centroids")
	check_numeric(ntries, "ntries")
	check_logical(error_skip, "error_skip")

	# Basis of records
	allb <- c('OBSERVATION', 'HUMAN_OBSERVATION', 'MACHINE_OBSERVATION',
		'MATERIAL_CITATION', 'MATERIAL_SAMPLE', 'PRESERVED_SPECIMEN',
		'FOSSIL_SPECIMEN', 'LIVING_SPECIMEN', 'LITERATURE', 'UNKNOWN', 'OCCURRENCE')
	if (!all(basis %in% allb) || is.null(basis)) {
		stop("Wrong given 'basis', see function help --> ?get_gbif()")
	}

	# Establishment
	alle <- c('native', 'casual', 'released', 'reproducing', 'established',
		'colonising', 'invasive', 'widespreadInvasive', 'spreading', 'naturalized',
		'managed', 'captive', 'cultivated', 'unestablished', 'failing')
	if (!all(establishment %in% alle) || is.null(establishment)) {
		stop("Wrong given 'establishment', see function help --> ?get_gbif()")
	}

	# Add_infos
	if (all(!is.null(add_infos))) {
		if (all(is.na(add_infos))) {
			stop("NA values not allowed for given 'add_infos'")
		}
	}

	# Geo class
	spatial.class <- c("Extent", "SpatExtent", "SpatialPolygon", "SpatialPolygons",
		"SpatialPolygonDataframe", "SpatialPolygonsDataFrame", "SpatVector", "sf")
	if (!is.null(geo)) {
		if (!class(geo)[1] %in% spatial.class) {
			stop("Wrong 'geo' class (not a spatial object)...")
		}
	}


	######################################################
	### Parameter config
	######################################################


	# Grain in the needed units
	grain_km  <- grain
	grain_m   <- grain_km * 1000

	# Fields
	gbif.info <- c('taxonKey', 'scientificName', 'acceptedTaxonKey',
		'acceptedScientificName', 'individualCount', 'occurrenceStatus',
		'establishmentMeans', 'degreeOfEstablishment', 'decimalLatitude',
		'decimalLongitude', 'basisOfRecord', 'coordinateUncertaintyInMeters',
		'countryCode', 'country', 'year', 'datasetKey', 'institutionCode',
		'publishingOrgKey', 'taxonomicStatus', 'taxonRank', add_infos)
	gbif.info <- gbif.info[order(gbif.info)]

	# Empty output
	e.output <- getGBIF(
		data.frame(matrix(
			ncol = length(gbif.info),
			nrow = 0,
			dimnames = list(NULL, gbif.info))
		)
	)

	# Summary helper
	summary_log <- data.frame(
		step = character(),
		removed = integer(),
		remaining = integer(),
		stringsAsFactors = FALSE
	)

	# Print helper for one-shot status messages. message() inserts no
	# separator once the arguments are pasted with paste0().
	vcat <- function(...) {
		if (isTRUE(verbose)) message(paste0(...), appendLF = FALSE)
	}

	# Empty output, with the method (once known) like every other output
	# 'reason' is shown when the empty output is printed (print.getGBIF())
	empty <- function(reason = NULL) {
		attr(e.output, "method") <- if (method == "auto") NULL else method
		attr(e.output, "reason") <- reason
		e.output
	}

	# A GBIF request that failed for good: one warning, whatever 'verbose'
	# (error_skip = TRUE), or an error with the same text
	fail_request <- function(what, e) {
		msg <- if (inherits(e, "gbif_request_error")) {
			paste0("GBIF ", what, " failed for '", sp_name, "' (taxonKey ", sp.key,
				") after ", e$attempts, " attempt(s) (", e$cause, "). No records ",
				"returned. Try again later, or raise 'ntries'.")
		} else {
			paste0("GBIF ", what, " failed for '", sp_name, "' (taxonKey ", sp.key,
				"): ", conditionMessage(e), ". No records returned. Try again later.")
		}
		if (error_skip) {
			warning(msg, call. = FALSE)
			return(empty(msg))
		}
		stop(msg, call. = FALSE)
	}

	# Stop, or return the empty output with a message if error_skip = TRUE
	fail <- function(msg) {
		if (error_skip) {
			if (isTRUE(verbose)) message(msg)
			return(empty(msg))
		}
		stop(msg, call. = FALSE)
	}


	######################################################
	### Backbone harmonization and N records
	######################################################


	# A failed name request (e.g. no connection): message and empty output,
	# or an error with error_skip = FALSE
	sp.key <- tryCatch(.gbif_match_taxon(sp_name, search = search, rank = rank,
		phylum = phylum, class = class, order = order, family = family,
		conf_match = conf_match, verbose = verbose),
		gbif_name_error = function(e) {
			msg <- paste0("GBIF name matching failed for '", sp_name, "' (",
				conditionMessage(e), "). No records returned. Check the connection ",
				"and try again later.")
			if (!error_skip) stop(msg, call. = FALSE)
			message(msg)
			structure(list(msg = msg), class = "gbif_failed")
		})
	if (inherits(sp.key, "gbif_failed")) return(empty(sp.key$msg))
	if (is.null(sp.key)) {
		return(empty(paste0("'", sp_name, "' was not matched in the GBIF backbone ",
			"(see get_status() and the 'search', 'rank', ... arguments)")))
	}

	# Study area: bounding box of 'geo' (as in 1.9.2)
	geo <- .gbif_geo(geo)

	# Number of records, counted within the 'geo' box
	counts <- .gbif_counts(sp.key, has_xy, spatial_issue, geo$wkt)
	gbif.records <- counts[["kept"]]
	if (isTRUE(verbose)) .gbif_print_counts(counts, has_xy, spatial_issue, geo$wkt)

	# Cancel request if n == 0
	if (gbif.records == 0) {
		if (isTRUE(verbose)) message("No species records found...")
		return(empty("GBIF has no records for this name with these settings"))
	}


	######################################################
	### Method
	######################################################


	if (method == "auto") {
		method <- .gbif_route(gbif.records, grain_km, has_xy)
		# Name the limit that decided; grid and download point to the help
		coarse <- grain_km >= 10 && isTRUE(has_xy)
		lim <- if (coarse) .GBIF_AUTO_COARSE else .GBIF_AUTO_FINE
		# In words, not with a math sign (some locales print it as <U+2265>)
		cond <- if (!isTRUE(has_xy)) "with has_xy not TRUE" else
			if (coarse) "for a grain of 10 km or more" else "for a grain below 10 km"
		chosen <- if (method == "search_noproto") "search" else method
		vcat(sprintf("Automatic choice: method = \"%s\" (%s records%s)\n", chosen,
			.gbif_fmt(gbif.records),
			if (gbif.records <= lim) {
				paste0("; the limit is ", .gbif_fmt(lim), " ", cond)
			} else {
				paste0(", above the limit of ", .gbif_fmt(lim), " ", cond,
					if (chosen != "search") "; see ?get_gbif" else "")
			}))
		if (method == "search_noproto") {
			# always shown, also with verbose = FALSE: not the usual method for this count
			message("The 'protolite' package is not installed: using search instead of ",
				"grid (slower). Install it with install.packages('protolite') to get grid ",
				"outputs (~10 km cells).")
			method <- "search"
		}
	}

	# Explicit search above GBIF's search limit
	if (method == "search" && gbif.records > .GBIF_SEARCH_CAP) {
		return(fail(paste0("More than 80,000 records (", .gbif_fmt(gbif.records),
			"): use method = 'grid' (~10 km cells) or method = 'download'")))
	}

	# Download: check GBIF credentials before any request
	if (method == "download") {
		creds <- .gbif_creds(occ_download_user, occ_download_pwd, occ_download_email)
		if (any(creds == "")) {
			return(fail(paste0("This query needs a GBIF download (", .gbif_fmt(gbif.records),
				" records", if (grain_km < 10) paste0(" at grain ", grain_km, " km") else "",
				") but GBIF credentials are missing. Give 'occ_download_user', 'occ_download_pwd' ",
				"and 'occ_download_email', or set GBIF_USER, GBIF_PWD and GBIF_EMAIL. ",
				"Or use method = 'grid' if ~10 km cells are enough.")))
		}
	}

	# Grid: one point per ~10 km cell, returned here (record-level filters do not apply)
	if (method == "grid") {
		.gbif_grid_warn(list(has_xy = has_xy, spatial_issue = spatial_issue,
			duplicates = duplicates, absences = absences, establishment = establishment,
			add_infos = add_infos, identic_xy = identic_xy, wConverted_xy = wConverted_xy,
			centroids = centroids))
		# progress: share of map tiles received
		if (.progress_start("get_gbif", NA_real_, verbose)) {
			on.exit(.progress_end("get_gbif"), add = TRUE)
		}
		g <- tryCatch(.gbif_grid(sp.key, sp_name, geo, basis, time_period, ntries),
			error = function(e) e)
		.progress_end("get_gbif")
		if (inherits(g, "error")) {
			# protolite missing is not a request failure
			if (!inherits(g, "gbif_request_error") && !.gbif_has_protolite()) {
				return(fail(conditionMessage(g)))
			}
			return(fail_request("grid", g))
		}
		vcat(sprintf("...grid: %s cells (basis, time_period, geo applied; record-level filters not)\n",
			.gbif_fmt(nrow(g))))
		ds <- attr(g, "datasets")
		out <- getGBIF(g)
		attr(out, "datasets") <- ds
		attr(out, "method") <- "grid"
		return(out)
	}


	######################################################
	### Retrieval: search or download
	######################################################


	vcat("Downloading the GBIF records of ", sp_name, "...\n")
	t.dl <- Sys.time()
	dl.info <- NULL
	if (method == "download") {
		dl <- tryCatch(.gbif_download(sp.key, geo, has_xy, spatial_issue, establishment,
			creds, verbose),
			error = function(e) e)
		if (inherits(dl, "error")) return(fail_request("download", dl))
		dl.info <- dl[c("key", "doi")]
		gbif.compile <- dl$data
	} else {
		# progress: share of the counted records received
		if (.progress_start("get_gbif", gbif.records, verbose)) {
			on.exit(.progress_end("get_gbif"), add = TRUE)
		}
		gbif.compile <- tryCatch(
			.gbif_search(sp.key, geo, gbif.records, has_xy, spatial_issue, gbif.info,
				ntries, absences, verbose),
			error = function(e) e
		)
		.progress_end("get_gbif")
		if (inherits(gbif.compile, "error")) return(fail_request("search", gbif.compile))
	}
	if (is.null(gbif.compile) || nrow(gbif.compile) == 0) {
		if (isTRUE(verbose)) message("No species records found...")
		return(empty("GBIF returned no records for this name with these settings"))
	}
	vcat(sprintf("%s records downloaded in %.1f s%s\n", .gbif_fmt(nrow(gbif.compile)),
		as.numeric(difftime(Sys.time(), t.dl, units = "secs")),
		if (isTRUE(attr(gbif.compile, "throttled"))) {
			"; GBIF asked to slow down (HTTP 429), rest fetched one at a time"
		} else ""))

	# Exactly the output fields (missing ones as NA), in their order
	gbif.compile <- as.data.frame(gbif.compile)
	missing.col <- gbif.info[!(gbif.info %in% names(gbif.compile))]
	gbif.compile[, missing.col] <- NA
	gbif.compile <- gbif.compile[, gbif.info]


	#############################################################
	#################### Records filtering ######################
	#############################################################

	# Initial number
	n_initial <- nrow(gbif.compile)

	# Has xy / not
	gbif.no_xy <- gbif.compile[
		is.na(gbif.compile$decimalLatitude) |
		is.na(gbif.compile$decimalLongitude),
	]
	gbif.xy <- gbif.compile[
		!is.na(gbif.compile$decimalLatitude) &
		!is.na(gbif.compile$decimalLongitude),
	]

	#### 1) Grain filtering
		
	# GBIF uncertainty
	id.certain <- gbif.xy$coordinateUncertaintyInMeters <= grain_m / 2
	id.certain[is.na(id.certain)] <- TRUE
	gbif.correct <- gbif.xy[id.certain, ]

	# GBIF lon/lat decimals
	if (grain_km < 110) {

		# Remove latitude or/and longitude with no decimals
		lonlat.format <- data.frame(
			lat = as.character(gbif.correct$decimalLatitude),
			lon = as.character(gbif.correct$decimalLongitude)
		)

		# Require decimals on BOTH lat and lon
		id.deci <- grepl("\\.", lonlat.format$lat) & grepl("\\.", lonlat.format$lon)
		gbif.correct <- gbif.correct[id.deci, ]

		grain_deg <- grain_m / 111320 # 111,320 meters ≈ 1 degree
		deci.chosen <- max(0, ceiling(-log10(grain_deg)))

		# Keep coordinates compatible with the input 'grain'
		declat <- gsub(".*\\.", "", lonlat.format[id.deci,1])
		declon <- gsub(".*\\.", "", lonlat.format[id.deci,2])
		id.grain <- nchar(declon) >= deci.chosen & nchar(declat) >= deci.chosen
		gbif.correct <- gbif.correct[id.grain, ]
	}

	# Removal summary
	n_after <- nrow(gbif.correct)
	summary_log <- log_step(
		log = summary_log, 
		step_name = "Grain filtering", 
		before = n_initial,
		after = n_after
	)


	#### 2) Removing xy duplicates
	if (!duplicates) {

		n_before <- nrow(gbif.correct)
		
		id.dup <- !duplicated(gbif.correct[, c("decimalLongitude","decimalLatitude")])
		gbif.correct <- gbif.correct[id.dup, ]

		# Removal summary
		n_after <- nrow(gbif.correct)
		summary_log <- log_step(
			log = summary_log, 
			step_name = "Duplicated records", 
			before = n_before,
			after = n_after
		)
	}


	#### 3) Removing absences
	if (!absences) {

		n_before <- nrow(gbif.correct)
		
		id.abs <- !(gbif.correct$individualCount %in% 0 |
					gbif.correct$occurrenceStatus %in% "ABSENT")
		gbif.correct <- gbif.correct[id.abs, ]

		# Removal summary
		n_after <- nrow(gbif.correct)
		summary_log <- log_step(
			log = summary_log, 
			step_name = "Absence records", 
			before = n_before,
			after = n_after
		)
	}


	#### 4) Select basis of records
	n_before <- nrow(gbif.correct)
	id.basis <- gbif.correct$basisOfRecord %in% basis
	gbif.correct <- gbif.correct[id.basis, ]
	
	# Removal summary
	n_after <- nrow(gbif.correct)
	summary_log <- log_step(
		log = summary_log, 
		step_name = "Basis selection", 
		before = n_before,
		after = n_after
	)


	#### 5) Select establishment of records
	n_before <- nrow(gbif.correct)
	id.esta <- gbif.correct$degreeOfEstablishment %in% establishment |
					is.na(gbif.correct$degreeOfEstablishment)
	gbif.correct <- gbif.correct[id.esta, ]
	
	# Removal summary
	n_after <- nrow(gbif.correct)
	summary_log <- log_step(
		log = summary_log, 
		step_name = "Establishment selection", 
		before = n_before,
		after = n_after
	)


	#### 6) Select records according to year range
	n_before <- nrow(gbif.correct)
	id.year <- gbif.correct$year >= min(time_period) &
					gbif.correct$year <= max(time_period)
	id.year[is.na(id.year)] <- TRUE
	gbif.correct <- gbif.correct[id.year, ]
	
	# Removal summary
	n_after <- nrow(gbif.correct)
	summary_log <- log_step(
		log = summary_log, 
		step_name = "Time frame", 
		before = n_before,
		after = n_after
	)

	
	#### 7) Remove records with identical xy
	if (nrow(gbif.correct) > 0) {
		if (!identic_xy){
			n_before <- nrow(gbif.correct)

			id.diff <- !(abs(gbif.correct[, "decimalLatitude"]) ==
						 abs(gbif.correct[, "decimalLongitude"]))
			gbif.correct <- gbif.correct[id.diff, ]

			# Removal summary
			n_after <- nrow(gbif.correct)
			summary_log <- log_step(
				log = summary_log, 
				step_name = "Identical records", 
				before = n_before,
				after = n_after
			)
		}
	}


	#### 8) Remove lon/lat missconverted
	if (!wConverted_xy && nrow(gbif.correct) > 0) {
		n_before <- nrow(gbif.correct)
		gbif.correct <- as.data.frame(gbif.correct)

		# Keep records with NA datasetKey
		gbif.na <- gbif.correct[is.na(gbif.correct$datasetKey), ]

		# Unique dataset keys (excluding NA)
		gbif.datasets <- unique(na.omit(gbif.correct$datasetKey))

		# Apply correction only if dataset > 50 records
		gbif.ddmm <-
		lapply(gbif.datasets, function(ds) {
			gbif.dataset <- gbif.correct[gbif.correct$datasetKey == ds, ]
			if (nrow(gbif.dataset) > 50) {
				# Set
				n <- nrow(gbif.dataset)
				# Matrix size
				mat.size <- if (n < 10000) {
					100
				} else if (n < 1e6) {
					1000
				} else {
					10000
				}
				# Dataset spatial extent
				lon_span <- diff(range(gbif.dataset$decimalLongitude, na.rm = TRUE))
				lat_span <- diff(range(gbif.dataset$decimalLatitude, na.rm = TRUE))
				dataset_span <- max(lon_span, lat_span)
				# Minimum span
				min.span <- max(1, min(5, dataset_span * 0.1))
				# Decimal imbalance threshold
				diff.param <- 1
				# Function
				gbif.dataset <- suppressWarnings(
					CoordinateCleaner::cd_ddmm(
						x = gbif.dataset,
						lon = "decimalLongitude",
						lat = "decimalLatitude",
						ds = "datasetKey",
						mat_size = mat.size,
						diff = diff.param,
						min_span = min.span
					)
				)
			}
			return(gbif.dataset)
		})
		gbif.Wna <- if (length(gbif.ddmm) > 0) {
			do.call("rbind", gbif.ddmm)
		} else {
			NULL
		}
		gbif.correct <- if (!is.null(gbif.Wna)) {
			rbind(gbif.na, gbif.Wna)
		} else {
			gbif.na
		}
		
		# Removal summary
		n_after <- nrow(gbif.correct)
		summary_log <- log_step(
			log = summary_log, 
			step_name = "Missconverted records", 
			before = n_before,
			after = n_after
		)
	}


	#### 9) Remove raster centroids
	if (!centroids && nrow(gbif.correct) > 0) {
		n_before <- nrow(gbif.correct)
		gbif.correct <- as.data.frame(gbif.correct)

		# Keep records with NA datasetKey
		gbif.na <- gbif.correct[is.na(gbif.correct$datasetKey), ]

		# Unique non-NA datasets
		gbif.datasets <- unique(na.omit(gbif.correct$datasetKey))

		# Apply correction only if dataset > 100 records
		gbif.round <- lapply(gbif.datasets, function(ds) {
			gbif.dataset <- gbif.correct[gbif.correct$datasetKey == ds, ]

			if (nrow(gbif.dataset) > 100) {

				gbif.temp <- suppressWarnings(
					try(
						CoordinateCleaner::cd_round(
							x = gbif.dataset,
							lon = "decimalLongitude",
							lat = "decimalLatitude",
							ds = "datasetKey",
							graphs = FALSE,
							verbose = FALSE,
							...
						),
						silent = TRUE
					)
				)

				if (!inherits(gbif.temp, "try-error")) {
					gbif.dataset <- gbif.temp
				}
			}
			return(gbif.dataset)
		})	
		gbif.Wna <- if (length(gbif.round) > 0) {
			do.call("rbind", gbif.round)
		} else {
			NULL
		}
		gbif.correct <- if (!is.null(gbif.Wna)) {
			rbind(gbif.na, gbif.Wna)
		} else {
			gbif.na
		}

		# Removal summary
		n_after <- nrow(gbif.correct)
		summary_log <- log_step(
			log = summary_log, 
			step_name = "Raster centroids", 
			before = n_before,
			after = n_after
		)
	}


	# Attributes shared by every output below
	set_attrs <- function(x) {
		attr(x, "filter_log") <- summary_log
		attr(x, "no_xy") <- gbif.no_xy
		attr(x, "method") <- method
		if (!is.null(dl.info)) {
			attr(x, "download_key") <- dl.info$key
			attr(x, "download_doi") <- dl.info$doi
		}
		x
	}

	if (nrow(gbif.correct) == 0) {
		if (nrow(gbif.no_xy) > 0) {
			if (isTRUE(verbose)) {
				message("No spatial records left after filtering...")
			}
			return(set_attrs(getGBIF(cbind(input_search = sp_name, gbif.no_xy))))

		} else {
			if (isTRUE(verbose)) message("No records left after filtering...")
			return(empty("no records left after filtering (see the filtering arguments)"))
		}
	}

	# ---- FINAL SUMMARY PRINT ----
	if (isTRUE(verbose)) {
		if (nrow(summary_log) > 0) {
			max_step_width <- max(nchar(summary_log$step))
			max_num_width <- max(
				nchar(as.character(summary_log$removed)),
				nchar(as.character(summary_log$remaining))
			)
		} else {
			max_step_width <- 10
			max_num_width <- 10
		}

		box_width <- max_step_width + max_num_width + 20
		sep_dash  <- strrep("-", box_width)

		vcat("Filtering of the records with coordinates:\n")
		vcat(sep_dash, "\n")
		print(summary_log, row.names = FALSE)
		vcat(sprintf("%-23s : %d\n", "Initial records", n_initial))
		vcat(sprintf("%-23s : %d\n", "Total removed", n_initial - nrow(gbif.correct)))
		vcat(sprintf("%-23s : %d\n", "Final records (XY)", nrow(gbif.correct)))
		vcat(sep_dash, "\n")
		vcat(sprintf("%-23s : %d\n", "Final records (no XY)", nrow(gbif.no_xy)))
	}

	# ---- RETURN AFTER PRINTING ----
	set_attrs(getGBIF(cbind(input_search = sp_name, gbif.correct)))
}
