#' gbif.range: Tools for GBIF Retrieval and Ecoregion-Based Species Range Mapping
#'
#' \code{gbif.range} provides a workflow to retrieve occurrence records from
#' GBIF, clean and filter them for spatial analyses, assemble or download
#' ecoregion layers, generate ecologically informed species range maps, and
#' evaluate the resulting maps against independent data.
#'
#' The package is designed around a typical workflow: (1) inspect or download
#' GBIF records with \code{get_gbif_count()} and \code{get_gbif()},
#' (2) retrieve taxonomic information with \code{get_status()},
#' (3) load packaged ecoregions with \code{read_ecoreg()} or create custom ones
#' with \code{make_ecoreg()} (from layers of \code{read_env()}), (4) build
#' range maps with \code{get_range()}, optionally clipped to the records'
#' elevation band, and (5) check those maps with \code{cv_range()} (jackknife
#' with few records), \code{robustness_range()} or \code{evaluate_range()}.
#'
#' Additional helpers include \code{get_doi()} for creating GBIF-derived
#' dataset DOIs, \code{obs_filter()} for grid-based thinning,
#' \code{make_tiles()} for splitting study extents into GBIF-ready polygons,
#' and a disk-based workflow built around \code{split_gbif_by_species()},
#' \code{species_csvs_to_ranges()}, and \code{read_range_rds()} for very large
#' downloaded GBIF tables.
#'
#' @docType package
#' @example inst/examples/gbif.range-package_help.R
#' @keywords package
"_PACKAGE"