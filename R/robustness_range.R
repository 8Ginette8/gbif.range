### ==================================================================
### robustness_range
### ==================================================================
#' Robustness of a Range Map to Resampling
#'
#' Rebuild a \code{get_range()} map from subsets of its occurrence data and
#' measure how stable it is: the share of the range that every rebuilt map
#' agrees on, and how often each cell is included.
#'
#' @param range_object \code{getRange} object returned by \code{get_range()}.
#' @param cv Character. How the records are split: \code{"random-cv"}
#' (default) or \code{"block-cv"} (spatial blocks, as in \code{cv_range()}).
#' @param nfolds Numeric. Number of folds, so number of rebuilt maps; each
#' map leaves one fold out: a whole number of 2 or more. Default \code{5}.
#' @param nblocks Numeric. Multiplier used when \code{cv = "block-cv"} to define
#' the number of spatial blocks as \code{nfolds * nblocks}. Default \code{6}
#' (30 blocks with 5 folds, as in \code{cv_range()}). Each block needs at
#' least 4 unique locations: with fewer than \code{4 * nfolds * nblocks}
#' locations, fewer blocks are used (\code{floor(locations / 4)}, at least
#' \code{nfolds}), with a message; below \code{4 * nfolds} locations,
#' \code{"block-cv"} stops.
#' @param seed Optional integer. Seed for the fold assignment (random state
#' restored afterwards). Default \code{NULL}.
#' @param verbose Logical. Should progress messages be printed?
#' In an interactive session, a line \code{running \\ 45\%} shows the share of
#' maps rebuilt; it is erased when done and never shown in scripts or
#' reports.
#' @details The unique locations of the records (coordinates rounded to 4
#' decimals) are split into \code{nfolds} folds. One map is rebuilt without
#' each fold, so every location is left out once and, with 5 folds, each map
#' uses about 80\% of the locations. The maps use the arguments stored in
#' \code{range_object} (strategy, overrides, elevation filter, ...) and are
#' rasters at its resolution \code{res}.
#'
#' The robustness index is the area included in all rebuilt maps divided by
#' the area included in at least one (cell areas in km2). It is 1 when every
#' map is identical and falls as the maps disagree. In tests on IUCN species
#' it tracked agreement with independent maps better than cross-validation
#' scores with 25 records or more; with fewer, use the jackknife of
#' \code{cv_range()}. Five random folds were as informative as ten and gave
#' repeatable indices; block folds are deterministic but slower.
#'
#' The frequency map counts, for each cell, how many rebuilt maps include
#' it. With 5 folds, 5 means the cell is there whichever records are left out
#' (stable); 4 means it is lost when one fold is left out, so it depends on
#' those records; low values (1 or 2) are areas added only when some records
#' are missing, usually outside the original range. Draw the original range on
#' top to see the difference (see the example).
#'
#' The index measures how stable the map is, not whether it is correct: a
#' method that always draws large areas can be very stable. Use it to spot
#' maps that depend on a few records, not to choose between strategies.
#' @return A list with \code{index} (robustness index), \code{frequency}
#' (\code{SpatRaster}: number of rebuilt maps including each cell, \code{NA}
#' outside all of them), \code{nfolds}, \code{cv}, \code{locations} (number
#' of unique locations) and \code{failed} (number of rebuilds that gave no
#' range; they count as empty maps).
#' @seealso \code{\link{get_range}}() to build the map, and
#' \code{\link{cv_range}}() for cross-validation and the jackknife.
#' @examples
#' \donttest{
#' eco_terra <- read_ecoreg("eco_terra", save_dir = tempdir())
#' obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")
#' if (gbif_have(eco_terra, obs_am)) {
#'   # Undated records are kept by get_gbif() by default; for the panda they
#'   # are doubtful (old or misplaced), so leave them out here
#'   obs_am <- obs_am[!is.na(obs_am$year), ]
#'   range_panda <- get_range(obs_am, eco_terra, "ECO_NAME")
#'   rb <- robustness_range(range_panda, seed = 1)
#'   print(rb$index)
#'   terra::plot(rb$frequency,
#'     main = "Number of rebuilt maps including each cell (out of 5)")
#'   # Original range on top
#'   terra::plot(range_panda$rangeOutput, add = TRUE, border = "red", lwd = 2)
#' }
#' }
#' @importFrom terra ext extend ifel cellSize global
#' @export
robustness_range <- function(range_object = NULL,
                             cv = "random-cv",
                             nfolds = 5,
                             nblocks = 6,
                             seed = NULL,
                             verbose = TRUE) {

  ######################################################
  ### Checks
  ######################################################

  if (!class(range_object) %in% "getRange") {
    stop("Given 'range_object' must be a 'getRange' object...")
  }
  if (!cv %in% c("random-cv", "block-cv")) {
    stop("Given 'cv' must be 'random-cv' or 'block-cv'...")
  }
  check_numeric(nfolds, "nfolds")
  check_numeric(nblocks, "nblocks")
  check_logical(verbose, "verbose")
  .check_nfolds(nfolds)

  ######################################################
  ### Folds over unique locations
  ######################################################

  xy.df <- range_object$init.args$occ_coord
  key <- .ra_key(round(as.matrix(xy.df[, c("decimalLongitude",
    "decimalLatitude")]), 4))
  loc <- .ra_loc(xy.df)
  n <- nrow(loc)
  if (n < nfolds) {
    stop("Fewer unique locations (", n, ") than folds (", nfolds, ")...")
  }
  if (n < 25) {
    message("Fewer than 25 unique locations (", n, "): the jackknife of ",
      "cv_range() is the better check for so few records.")
  }
  if (!is.null(seed)) .local_seed(seed)
  if (cv == "block-cv") {
    fold <- make_blocks(nfolds = nfolds, df = as.data.frame(loc),
      nblocks = .n_blocks(nfolds, nblocks, n))
  } else {
    fold <- make_blocks(nfolds = nfolds, npoints = n)
  }
  fold.rec <- fold[match(key, .ra_key(loc))]

  ######################################################
  ### Rebuild nfolds maps
  ######################################################

  args0 <- .refit_args(range_object)
  maps <- vector("list", nfolds)
  # progress: share of maps rebuilt
  if (.progress_start("robustness_range", nfolds, verbose)) {
    on.exit(.progress_end("robustness_range"), add = TRUE)
  }
  for (i in seq_len(nfolds)) {
    args.rb <- args0
    args.rb$occ_coord <- xy.df[fold.rec != i, ]
    args.rb$format <- "SpatRaster"
    args.rb$verbose <- FALSE
    fit <- tryCatch(suppressWarnings(do.call(get_range, args.rb)),
      error = function(e) NULL)
    if (!is.null(fit)) maps[[i]] <- fit$rangeOutput
    .progress_tick("robustness_range")
  }
  .progress_end("robustness_range")
  ok <- !vapply(maps, is.null, logical(1))
  failed <- sum(!ok)
  if (failed) {
    warning(failed, " of ", nfolds, " rebuilt maps gave no range (counted as ",
      "empty maps).", call. = FALSE)
  }
  if (!any(ok)) stop("No rebuilt map gave a range...")

  ######################################################
  ### Frequency map and index
  ######################################################

  # All maps lie on the same global grid (get_range(format = "SpatRaster")):
  # extend them to their common extent and count
  e <- Reduce(terra::union, lapply(maps[ok], terra::ext))
  freq <- Reduce(`+`, lapply(maps[ok], function(m) {
    m <- terra::extend(m, e)
    terra::ifel(is.na(m), 0, 1)
  }))
  freq <- terra::ifel(freq > 0, freq, NA)
  names(freq) <- "frequency"
  area <- terra::cellSize(freq, unit = "km")
  a.any <- terra::global(terra::ifel(freq >= 1, area, NA), "sum", na.rm = TRUE)[1, 1]
  a.all <- terra::global(terra::ifel(freq >= nfolds, area, NA), "sum", na.rm = TRUE)[1, 1]
  index <- if (is.finite(a.all)) a.all / a.any else 0

  if (isTRUE(verbose)) {
    message("Robustness index: ", round(index, 3), " (", nfolds, " maps, ", cv,
      ", ", n, " unique locations)")
  }
  list(index = index, frequency = freq, nfolds = nfolds, cv = cv,
    locations = n, failed = failed)
}
