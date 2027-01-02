### =========================================================================
### Set get_range class
### =========================================================================
#' Reference Class for \code{get_range()} Results
#'
#' Stores the original arguments used to build a range map and the resulting
#' spatial output.
#'
#' @return A generator object of reference class \code{"getRange"}, used to
#' instantiate objects with three fields: \code{init.args} (the original
#' arguments used to build the range map), \code{rangeOutput} (the
#' resulting spatial output) and \code{diagnostics} (a short summary of what
#' \code{get_range()} did; \code{NULL} for objects of gbif.range < 2.0.0).
#' @export
getRange <- setRefClass("getRange",
                        fields = list(
                          init.args = "ANY",
                          rangeOutput = "ANY",
                          diagnostics = "ANY"
                        )
)

### =========================================================================
### Set get_gbif class
### =========================================================================
#' Constructor for \code{getGBIF} Objects
#'
#' Wrap a data frame in the \code{getGBIF} class used by downstream functions
#' in the package.
#'
#' @param df A data frame containing GBIF occurrence records.
#' @return An object of class \code{c("getGBIF", "data.frame")}. Printed with no
#' records, it shows one line with the reason (e.g. missing GBIF credentials)
#' instead of its empty columns.
#' @export
getGBIF <- function(df) {
    if (!is.data.frame(df)) {
        stop("Input must be a data.frame")
    }
    structure(df, class = c("getGBIF", "data.frame"))
}

# An empty get_gbif() output prints one line with the reason instead of the
# list of its empty columns (which hid the message printed before it). The
# object is unchanged; with records, the usual data.frame print.
#' @rdname getGBIF
#' @param x A \code{getGBIF} object.
#' @param ... Passed to the \code{data.frame} print method.
#' @export
print.getGBIF <- function(x, ...) {
    if (nrow(x) == 0) {
        r <- attr(x, "reason")
        cat("getGBIF: no records", if (length(r)) paste0(". ", r) else "", "\n", sep = "")
        return(invisible(x))
    }
    NextMethod()
}

### =========================================================================
### Short print of getRange objects
### =========================================================================
# Printing a getRange object (typing its name) gives a short summary instead
# of every field (the default for reference classes). The object, its fields,
# str() and saveRDS() / readRDS() are unchanged.
#' @rdname getRange-class
#' @param object A \code{getRange} object.
#' @importFrom methods setMethod show
#' @exportMethod show
setMethod("show", "getRange", function(object) {
  ro <- object$rangeOutput; d <- object$diagnostics; a <- object$init.args
  if (inherits(ro, "uninitializedField")) ro <- NULL
  if (inherits(d, "uninitializedField")) d <- NULL
  if (inherits(a, "uninitializedField") || !is.list(a)) a <- NULL
  if (is.null(ro) && is.null(d) && is.null(a)) {
    cat("gbif.range map: empty (no range computed yet)\n")
    return(invisible(object))
  }
  # species
  # (terra objects read back with readRDS() without terra::unwrap() are
  # empty pointers: never fail on them)
  ok <- function(expr) tryCatch(expr, error = function(e) NULL)
  sp <- NULL
  if (inherits(ro, c("SpatVector", "sf"))) {
    sp <- ok(if ("species" %in% names(ro)) as.character(unique(as.data.frame(ro)[["species"]])))
  } else if (inherits(ro, "SpatRaster")) {
    sp <- ok(setdiff(names(ro)[1], c("range", "layer")))
  }
  if (!length(sp) && is.data.frame(a$occ_coord) && "input_search" %in% names(a$occ_coord)) {
    sp <- as.character(unique(a$occ_coord$input_search))
  }
  sp <- sp[!is.na(sp) & nzchar(sp)]
  sp <- if (length(sp)) paste(sp, collapse = ", ") else "(unnamed)"
  st <- if (!is.null(d$strategy)) d$strategy else a$strategy
  cat("gbif.range map: ", sp, if (length(st)) paste0(" (", st[1], ")"), "\n", sep = "")
  # locations
  if (!is.null(d$locations)) {
    nout <- if (is.null(d$outside)) 0 else d$outside
    niso <- if (is.null(d$isolated)) 0 else d$isolated
    cat(d$locations - nout - niso, " locations used, ", nout, " outside, ",
      niso, " isolated\n", sep = "")
  } else {
    cat("No diagnostics (range made with gbif.range < 2.0.0)\n")
  }
  # output
  neco <- if (is.data.frame(d$ecoregions)) nrow(d$ecoregions) else
    if (inherits(ro, c("SpatVector", "sf"))) ok(nrow(ro)) else NA
  if (!length(neco)) neco <- NA
  what <- if (inherits(ro, "SpatRaster")) {
    rs <- ok(signif(terra::res(ro)[1], 3))
    if (length(rs)) paste0("raster at ", rs, " degree (SpatRaster)") else "raster (SpatRaster)"
  } else if (inherits(ro, "SpatVector")) "polygons (SpatVector)"
  else if (inherits(ro, "sf")) "polygons (sf)"
  else if (is.null(ro)) "no range output" else paste0("(", class(ro)[1], ")")
  cat(if (!is.na(neco)) paste0(neco, " ecoregion", if (neco != 1) "s", ", "),
    what, "\n", sep = "")
  cat("See $rangeOutput, $diagnostics, $init.args\n")
  invisible(object)
})
