### ==================================================================
### cv_range
### ==================================================================
#' Evaluate a Range Map by Cross-Validation
#' 
#' Rebuild a \code{get_range()} model repeatedly from subsets of the occurrence
#' data stored in a \code{getRange} object and evaluate each rebuild against
#' held-out observations.
#' 
#' @param range_object \code{getRange} object. Typically returned by
#' \code{get_range()}.
#' @param cv Character. String specifying the cross-validation strategy:
#' \code{"random-cv"}, \code{"block-cv"} or \code{"jackknife"}. With fewer
#' than 25 unique locations, \code{"jackknife"} is always used (with a
#' message).
#' @param nfolds Numeric. Number of folds: a whole number of 2 or more (not
#' used by the jackknife).
#' @param nblocks Numeric. Multiplier used when \code{cv = "block-cv"} to define
#' the total number of spatial blocks as \code{nfolds * nblocks}. Default
#' \code{6} (30 blocks with 5 folds; see Details). Each block needs at least 4
#' unique locations: with fewer than \code{4 * nfolds * nblocks} locations,
#' fewer blocks are used (\code{floor(locations / 4)}, at least
#' \code{nfolds}), with a message; below \code{4 * nfolds} locations,
#' \code{"block-cv"} stops.
#' @param backpoints Numeric. Number of regularly spaced background points used
#' as pseudo-absences. Default is \code{10000}.
#' @param seed Optional integer. Seed for the fold assignment, so that a
#' cross-validation can be repeated exactly. The global random state is
#' restored afterwards. Default \code{NULL} (no seed).
#' @param verbose Logical. Should progress messages be printed?
#' In an interactive session, a line \code{running \\ 45\%} shows the share of
#' folds (or jackknife locations) done; it is erased when done and never shown in scripts or
#' reports.
#' @details The function rebuilds the range map \code{nfolds} times. In each
#' iteration, one fold is reserved for evaluation and the remaining folds are
#' used for training.
#'
#' Three strategies are available: random cross-validation, spatial block
#' cross-validation and the jackknife (below). Block cross-validation reduces
#' the influence of spatial autocorrelation by grouping nearby observations
#' before splitting them across folds. Random folds are samples of the same
#' data, with the same spatial pattern and biases, so a high score shows that
#' the map fits its own records, not that the range is correct.
#'
#' With spatial blocks, the verdict depends mainly on the number of blocks.
#' Few large blocks hold out whole populations, so they test whether the map
#' reaches populations with no records; this penalises \code{strategy =
#' "strict"} by design, since it does not extend there. Many small blocks
#' approach random cross-validation. In tests on three Australian species,
#' held-out sensitivity of strict maps rose from 0.32-0.62 with 10 blocks to
#' 0.60-0.74 with 30 and 0.81-0.87 with 50 (random: 0.86-0.91). There is no
#' right number without an independent reference, so use block and random
#' cross-validation as rough checks only: \code{robustness_range()} (25
#' records or more) and the jackknife (fewer) are the main checks.
#'
#' Because true absences are generally unavailable, the evaluation uses a
#' regular grid of background points as pseudo-absences and reports precision,
#' sensitivity, specificity, and TSS.
#'
#' \strong{Jackknife} (\code{cv = "jackknife"}, and always with fewer than 25
#' unique locations): each unique location (coordinates rounded to 4
#' decimals) is left out in turn, the range is rebuilt from the others, and
#' the left-out location is checked against the rebuilt polygons. The result
#' is the jackknife sensitivity, the share of left-out locations inside the
#' range built without them. Background points are not used. With few
#' records, random and block folds are too small to judge a map; in tests on
#' IUCN species, the jackknife sensitivity tracked agreement with independent
#' maps best below 25 records (and \code{robustness_range()} above).
#'
#' Refits use the arguments stored in \code{range_object} (strategy, buffer,
#' elevation filter, ...). Records outside the extent of the range map are
#' removed first.
#' @return A data frame with one row per fold plus a \code{Mean} row, and the
#' columns \code{TP}, \code{FA}, \code{TA}, \code{FP}, \code{Precision},
#' \code{Sensitivity}, \code{Specificity}, and \code{TSS}. For the jackknife,
#' one row per left-out location (\code{JK1}, \code{JK2}, ...): \code{TP} = 1
#' when it falls inside the rebuilt range, \code{FA} = 1 otherwise, and only
#' \code{Sensitivity} is computed (the other columns are \code{NA}); the
#' \code{Mean} row gives the jackknife sensitivity. The strategy used is
#' stored in \code{attr(x, "cv")}.
#' @references
#' Roberts, D. R., Bahn, V., Ciuti, S., Boyce, M. S., Elith, J., Guillera-
#' Arroita, G., ... & Dormann, C. F. (2017). Cross-validation strategies
#' for data with temporal, spatial, hierarchical, or phylogenetic structure.
#' Ecography, 40(8), 913-929. \doi{10.1111/ecog.02881}
#'
#' Chauvier, Y., Zimmermann, N. E., Poggiato, G., Bystrova, D., Brun, P.,
#' & Thuiller, W. (2021). Novel methods to correct for observer and sampling
#' bias in presence-only species distribution models. Global Ecology and
#' Biogeography, 30(11), 2312-2325. \doi{10.1111/geb.13383}
#' @seealso \code{\link{get_range}}() to build the range map being evaluated,
#' \code{\link{robustness_range}}() for the stability of the map under
#' resampling, and \code{\link{make_blocks}}() for the underlying
#' fold-assignment logic.
#' @example inst/examples/cv_range_help.R
#' @importFrom terra ext extract vect relate
#' @export
cv_range <- function(range_object = NULL,
                     cv = 'random-cv',
                     nfolds = 5,
                     nblocks = 6,
                     backpoints = 1e4,
                     seed = NULL,
                     verbose = TRUE) {

  ######################################################
  ### Stop messages
  ######################################################


  # Main
  if (!class(range_object)%in%"getRange") {
    stop("Given 'range_object' must be a 'getRange' object...")
  }
  if (!cv %in% c("random-cv", "block-cv", "jackknife")) {
    stop("Given 'cv' must be 'random-cv', 'block-cv' or 'jackknife'...")
  }
  check_numeric(nfolds, "nfolds")
  check_numeric(nblocks, "nblocks")
  check_numeric(backpoints, "backpoints")
  check_logical(verbose, "verbose")
  if (cv != "jackknife") .check_nfolds(nfolds)


  ######################################################
  ### Code
  ######################################################


  # First remove observations considered outliers in get_range()
  # (outside range extent)
  xy.df <- range_object$init.args$occ_coord
  r.ext <- terra::ext(range_object$rangeOutput)
  Xrm.cond <- xy.df$decimalLongitude >= r.ext[1] &
                  xy.df$decimalLongitude <= r.ext[2]
  Yrm.cond <-  xy.df$decimalLatitude >= r.ext[3] &
                  xy.df$decimalLatitude <= r.ext[4]
  xy.df <- xy.df[Xrm.cond & Yrm.cond, ]

  # Jackknife below 25 unique locations (2.0.0; also avoids folds without
  # presences, which made 1.9.2 fail with <= 10 records)
  n.loc <- nrow(.ra_loc(xy.df))
  if (cv != "jackknife" && n.loc < 25) {
    message("Fewer than 25 unique locations (", n.loc, "): jackknife instead of '",
      cv, "'.")
    cv <- "jackknife"
  }
  args0 <- .refit_args(range_object)
  if (cv == "jackknife") {
    return(.cv_jackknife(args0, xy.df, verbose))
  }
  if (!is.null(seed)) .local_seed(seed)

  # Samples n regular background points over the original range extent
  x.interv <- (r.ext[2] - r.ext[1]) / (sqrt(backpoints) - 1)
  y.interv <- (r.ext[4] - r.ext[3]) / (sqrt(backpoints) - 1)
  lx <- seq(r.ext[1], r.ext[2], x.interv)
  ly <- seq(r.ext[3], r.ext[4], y.interv)
  bp.xy <- expand.grid(decimalLongitude = lx,
                       decimalLatitude = ly)

  # Combine observations with background
  obs.xy <- xy.df[, c("decimalLongitude", "decimalLatitude")]
  all.xy <- rbind(obs.xy, bp.xy)
  all.xy$Pres <- 0
  all.xy[seq_len(nrow(obs.xy)), "Pres"] <- 1

  # Create cv strata
  if (cv %in% "block-cv") {

    # Normal strata vector
    xy.pres <- all.xy$Pres

    # Inputs for bcv strata
    if (nrow(obs.xy) > 1e4) {
      xy.samp <- sample(x = seq_len(nrow(obs.xy)), size = 1e4)
      xy.pres[seq_len(nrow(obs.xy))][-xy.samp] <- 0
    }

    # Run blocking function (at least 4 unique locations per block)
    cv.strat <- make_blocks(
      nfolds = nfolds,
      df = all.xy[,c("decimalLongitude","decimalLatitude")],
      nblocks = .n_blocks(nfolds, nblocks, n.loc),
      pres = xy.pres
    )

  # For random-cv
  } else {
    cv.strat <- make_blocks(
      nfolds = nfolds,
      npoints = nrow(all.xy)
    )
  }

  # Prepare the evaluation df
  cv.df <- as.data.frame(matrix(NA, nfolds + 1, 8))
  row.names(cv.df) <- c(sprintf("CV%d", 1:nfolds),"Mean")
  colnames(cv.df) <- c("TP", "FA", "TA", "FP",
                        "Precision", "Sensitivity", "Specificity", "TSS")

  # Run nfolds time the get_range function + evaluation
  # progress: share of folds done
  if (.progress_start("cv_range", nfolds, verbose)) {
    on.exit(.progress_end("cv_range"), add = TRUE)
  }
  for (i in 1:nfolds)
  {

    # Extract all but %nfolds
    xy.fit <- all.xy[!cv.strat %in% i,]
    xy.eval <- all.xy[cv.strat %in% i,]

    # Run get_range with the stored arguments
    # FIX 2.0.0: arguments are passed generically, so refits use the same
    # strategy, overrides and elevation filter
    args.cv <- args0
    args.cv$occ_coord <- xy.fit[xy.fit$Pres %in% 1,]
    args.cv$format <- "SpatRaster"
    args.cv$verbose <- FALSE
    # the elevation-coverage warning was given by get_range(): not per fold
    range.cv <- withCallingHandlers(do.call(get_range, args.cv),
      gbif_range_elev_cover = function(w) invokeRestart("muffleWarning"))
    names(range.cv$rangeOutput) <- "layer"

    # Create data to calculate TP,FA,TA & FP
    Pred <- terra::extract(
      x = range.cv$rangeOutput,
      y = as.data.frame(xy.eval[ ,c("decimalLongitude", "decimalLatitude")])
    )
    xy.eval$Pred <- Pred$layer
    xy.eval[is.na(xy.eval$Pred), "Pred"] <- 0

    # Generate evaluation metrics
    cv.df[i, "TP"] <-
      as.integer(length(which(xy.eval$Pres %in% 1 & xy.eval$Pred %in% 1)))
    cv.df[i, "FA"] <-
      as.integer(length(which(xy.eval$Pres %in% 1 & xy.eval$Pred %in% 0)))
    cv.df[i, "TA"] <-
      as.integer(length(which(xy.eval$Pres %in% 0 & xy.eval$Pred %in% 0)))
    cv.df[i, "FP"] <-
      as.integer(length(which(xy.eval$Pres %in% 0 & xy.eval$Pred %in% 1)))
    cv.df[i, "Precision"] <-
      cv.df[i, "TP"] / (cv.df[i, "TP"] + cv.df[i, "FP"])
    cv.df[i, "Sensitivity"] <-
      cv.df[i, "TP"] / (cv.df[i, "TP"] + cv.df[i, "FA"])
    cv.df[i, "Specificity"] <-
      cv.df[i, "TA"] / (cv.df[i, "TA"] + cv.df[i, "FP"])
    cv.df[i, "TSS"] <-
      cv.df[i, "Sensitivity"] + cv.df[i, "Specificity"] - 1
    .progress_tick("cv_range")
  }
  .progress_end("cv_range")
  
  # Finalize average
  cv.df[nfolds+1, ] <- apply(cv.df[1:nfolds, ], 2, mean, na.rm = TRUE)
  attr(cv.df, "cv") <- cv
  return(cv.df)
}

# Jackknife: leave each unique location out, rebuild, check it
.cv_jackknife <- function(args0, xy.df, verbose) {
  loc <- .ra_loc(xy.df)
  n <- nrow(loc)
  if (n < 2) stop("The jackknife needs at least 2 unique locations...")
  key <- .ra_key(round(as.matrix(xy.df[, c("decimalLongitude",
    "decimalLatitude")]), 4))
  cv.df <- as.data.frame(matrix(NA_real_, n + 1, 8))
  row.names(cv.df) <- c(sprintf("JK%d", seq_len(n)), "Mean")
  colnames(cv.df) <- c("TP", "FA", "TA", "FP",
                       "Precision", "Sensitivity", "Specificity", "TSS")
  # progress: share of locations done
  if (.progress_start("cv_range", n, verbose)) {
    on.exit(.progress_end("cv_range"), add = TRUE)
  }
  for (j in seq_len(n)) {
    args.jk <- args0
    args.jk$occ_coord <- xy.df[key != .ra_key(loc[j, , drop = FALSE]), ]
    args.jk$format <- "SpatVector"
    args.jk$verbose <- FALSE
    # a refit that fails (e.g. no record left inside the ecoregions) has no
    # range: the left-out location counts as missed
    fit <- tryCatch(suppressWarnings(do.call(get_range, args.jk)),
      error = function(e) NULL)
    inside <- !is.null(fit) && any(terra::relate(terra::vect(loc[j, , drop = FALSE],
      crs = "EPSG:4326"), fit$rangeOutput, "intersects"))
    cv.df[j, c("TP", "FA", "Sensitivity")] <- c(inside, !inside, inside)
    .progress_tick("cv_range")
  }
  .progress_end("cv_range")
  cv.df[n + 1, ] <- apply(cv.df[seq_len(n), ], 2, mean)
  attr(cv.df, "cv") <- "jackknife"
  cv.df
}

# Stored arguments for refits. The ecoregion layer is reduced once to the ecoregions holding a record and their invalid
# geometries are repaired once (as get_range() does), so refits give the
# same maps without repeating that work.
.refit_args <- function(range_object) {
  a <- range_object$init.args
  # Layers not saved in .rds files (read_range_rds() without them)
  if (is.null(a[["ecoreg"]])) {
    stop("The ecoregion layer is missing from 'range_object' (e.g. a range ",
      "read from an .rds file): give it with read_range_rds(file, ecoreg = ...) ",
      "or x$init.args$ecoreg <- <your ecoregion layer>.", call. = FALSE)
  }
  if (is.null(a[["elevation"]]) && !is.null(range_object$diagnostics$elevation)) {
    stop("The elevation raster used by 'range_object' is missing (e.g. a ",
      "range read from an .rds file): give it with read_range_rds(file, ",
      "elevation = ...) or x$init.args$elevation <- <your DEM>.", call. = FALSE)
  }
  eco <- a[["ecoreg"]]
  coast <- attr(eco, "coast_clipped")
  if (!inherits(eco, "SpatVector")) eco <- terra::vect(eco)
  attr(eco, "coast_clipped") <- NULL
  # as get_range(): lon/lat, unnamed polygons labelled on the whole layer
  # (labels from the row numbers, before the layer is reduced)
  ef <- .eco_fix(eco, coast, a$ecoreg_name, verbose = FALSE)
  eco <- ef$eco; coast <- ef$coast
  pv <- terra::vect(.ra_loc(a$occ_coord), type = "points", crs = "epsg:4326")
  eco <- .ra_repair(eco[rowSums(terra::relate(eco, pv, "intersects")) > 0, ])
  attr(eco, "coast_clipped") <- coast
  a$ecoreg <- eco
  a
}

# Set a seed in the caller and restore the global random state when the
# caller exits
.local_seed <- function(seed, envir = parent.frame()) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  do.call(on.exit, list(substitute({
    if (HAD) assign(".Random.seed", OLD, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, list(HAD = had, OLD = old)), add = TRUE), envir = envir)
  set.seed(seed)
}

# 'nfolds': a whole number of 2 or more
.check_nfolds <- function(nfolds) {
  if (!(is.numeric(nfolds) && length(nfolds) == 1 && is.finite(nfolds) &&
      nfolds >= 2 && nfolds == round(nfolds))) {
    stop("'nfolds' must be a whole number of 2 or more.", call. = FALSE)
  }
  invisible(NULL)
}

# Number of spatial blocks for cv_range() and robustness_range(): at least 4
# unique locations per block, never fewer blocks than folds
.n_blocks <- function(nfolds, nblocks, n.loc) {
  k <- min(nfolds * nblocks, floor(n.loc / 4))
  if (k < nfolds) {
    stop("Too few unique locations (", n.loc, ") for ", nfolds, " spatial ",
      "blocks (at least ", 4 * nfolds, " needed, 4 per block); use ",
      "cv = 'random-cv' or fewer folds.", call. = FALSE)
  }
  if (k < nfolds * nblocks) {
    message(n.loc, " unique locations: ", k, " spatial blocks instead of ",
      nfolds * nblocks, " (at least 4 locations per block).")
  }
  k
}
