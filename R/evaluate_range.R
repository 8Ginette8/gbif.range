### ==================================================================
### evaluate_range
### ==================================================================
#' Evaluate Range Maps Against Independent Validation Data
#' 
#' Compare range maps produced by \code{get_range()} with external validation
#' data, such as species distribution models (SDMs; binary maps or continuous
#' suitability maps, binarized at \code{threshold}) or expert-derived range
#' maps, and summarize precision, sensitivity, specificity, and TSS.
#'
#' @param root_dir Character. String giving the root directory that contains both
#' the generated range maps and the validation data.
#' @param valData_dir Character. String giving the directory, relative to
#' \code{root_dir}, containing the validation data.
#' @param ecoRM_dir Character. String giving the directory, relative to
#' \code{root_dir}, containing range maps generated with \code{get_range()}.
#' @param valData_type Character. String indicating the expected validation-data
#' format: \code{"SHP"} or \code{"TIFF"}.
#' @param verbose Logical. Should progress information be printed while the
#' comparison is running? In an interactive session, a line \code{running \\ 45\%} shows the share of
#' species done; it is erased when done and never shown in scripts or
#' reports.
#' @param print_map Logical. If \code{TRUE}, write a PDF overlay map for each
#' evaluated species (also with \code{verbose = FALSE}).
#' @param mask Optional \code{SpatRaster}. Used as a study-area mask and common
#' comparison domain.
#' @param res_fact Optional integer. Aggregation factor used to coarsen the
#' native resolution before comparison.
#' @param threshold Numeric between 0 and 1. Validation cells with a value of
#' at least \code{threshold} are presences, the others absences. Applies to
#' binary (0/1) and continuous (e.g. SDM suitability) validation maps alike;
#' 0/1 maps give the same result for any threshold above 0. Validation values
#' must lie between 0 and 1. Default \code{0.5}.
#' @details TIFF validation files must have file names matching the species
#' names of the range maps. Shapefile-based validation data must include a
#' column named \code{sci_name} with matching species names. Names are matched
#' exactly, except that \code{"_"} and spaces count as the same and the
#' \code{"range_speciesKey_<key>_"} prefix of files written by
#' \code{species_csvs_to_ranges(range_save_as = "tif")} is ignored; two files
#' giving the same name stop with a message. A validation map in another
#' coordinate system is projected whole onto the grid of the range map.
#'
#' Empty (\code{NA}) cells of the validation data are not evaluated: without
#' \code{mask}, the comparison area is the validation cells with a value.
#' With a \code{mask}, the same holds for maps with absences (0/1 or
#' continuous). Presence-only validation data (no value below
#' \code{threshold}, such as a rasterized expert range or a shapefile) are the
#' exception: there, \code{NA} cells inside the \code{mask} are absences.
#' Without a \code{mask}, they have no absences, and Spec and TSS are
#' \code{NaN}, with a warning.
#'
#' The function can optionally mask the focal study region and aggregate maps to
#' coarser resolutions before calculating evaluation metrics, which is useful
#' when comparing products with different native resolutions.
#' @return A list with two elements: \code{df_eval}, a data frame containing
#' per-species evaluation statistics, and \code{overlay_list}, a list of raster
#' overlays used for plotting and inspection.
#' @references
#' Pinkert, S., Sica, Y. V., Winner, K., & Jetz, W. (2023). The potential of
#' ecoregional range maps for boosting taxonomic coverage in ecology and
#' conservation. Ecography, 12, e06794. \doi{10.1111/ecog.06794}
#' @seealso \code{\link{get_range}}() to generate the range maps being
#' evaluated, and \code{\link{cv_range}}() for cross-validation against the
#' original occurrence data instead of external validation data.
#' @example inst/examples/evaluate_range_help.R
#' @importFrom terra rast ext crs project aggregate rasterize crop extend resample values classify ncol nrow plot
#' @importFrom sf st_read st_as_sf st_union st_drop_geometry st_transform
#' @importFrom grDevices dev.off pdf
#' @importFrom graphics legend
#' @export
evaluate_range <- function(root_dir = NULL,
                       valData_dir = NULL,
                       ecoRM_dir = NULL,
                       valData_type = NULL,
                       verbose = TRUE,
                       print_map = TRUE,
                       mask = NULL,
                       res_fact = NULL,
                       threshold = 0.5) {

  ######################################################
  ### Stop messages
  ######################################################


  check_null_na(root_dir, "root_dir")
  check_null_na(valData_dir, "valData_dir")
  check_null_na(ecoRM_dir, "ecoRM_dir")
  if (!valData_type%in%c("SHP","TIFF")) {
    stop("Given 'valData_type' must be SHP or TIFF...")
  }
  check_null_na(verbose, "verbose")
  check_null_na(print_map, "print_map")
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold) ||
    threshold <= 0 || threshold > 1) {
    stop("Given 'threshold' must be one number in (0, 1]...")
  }


  ######################################################
  ### Code
  #####################################################


  # No root_dir
  if (is.null(root_dir)){
    stop(
      "Please provide a main working directory 'root_dir'... \n"
      )
  }

  # Create dummy objects 
  overlay.list <- list()
  df.eval <- NULL
  
  # Get ecoRM file list
  f.list.eco.full <- list.files(
    path = file.path(root_dir, ecoRM_dir),
    pattern = ".tif",
    full.names = TRUE
  )
  f.list.eco <- sub("\\.tif$", "", basename(f.list.eco.full))
  
  # Retrieve valData
  shp.names <- unique(
    list.files(
      path = file.path(root_dir, valData_dir),
      pattern = "\\.shp$",
      full.names = TRUE
    )
  )
  
  if (length(shp.names) != 0) {
    shp.files <- do.call(rbind, lapply(shp.names, sf::st_read,
      quiet = !isTRUE(verbose)))

    if (any(duplicated(shp.files$sci_name))) {
      unique.sci.names <- unique(shp.files$sci_name)

      grouped.geometries <-
      lapply(unique.sci.names, function(name) {
        geoms <- shp.files[sf::st_drop_geometry(shp.files)$sci_name == name, ]
        sf::st_union(geoms)
      })

      shp.files <- data.frame(
        sci_name = unique.sci.names,
        geometry = do.call(c, grouped.geometries)
      )
      shp.files <- sf::st_as_sf(shp.files)
    }

    f.list.valRM <- shp.files$sci_name

  } else {
    f.list.valRM.full <- list.files(
      path = file.path(root_dir, valData_dir),
      pattern = "\\.tif$",
      full.names = TRUE,
      recursive = TRUE
    )

    f.list.valRM <- sub("\\.tif$", "", basename(f.list.valRM.full))
    valData_type <- "TIFF"
  }
  
  # Check and report match of file names
  if (length(f.list.valRM) == 0) {
    stop("No validation data found in 'valData_dir' (no .shp file, and no ",
      ".tif file).", call. = FALSE)
  }

  # Names are matched without the 'range_speciesKey_<key>_' prefix of
  # species_csvs_to_ranges() files, with '_' and spaces treated the same;
  # otherwise exactly (#28)
  f.list.eco <- sub("^range_speciesKey_[^_]+_", "", f.list.eco)
  eco.key <- .eval_name(f.list.eco)
  val.key <- .eval_name(f.list.valRM)
  for (side in list(list(eco.key, f.list.eco, "range maps"),
                    list(val.key, f.list.valRM, "validation data"))) {
    d <- unique(side[[1]][duplicated(side[[1]])])
    if (length(d)) {
      stop("Two or more ", side[[3]], " give the same species name ('",
        paste(side[[2]][side[[1]] %in% d], collapse = "', '"), "'): keep ",
        "one per species.", call. = FALSE)
    }
  }
  f.list.matches <- f.list.eco[eco.key %in% val.key]
  if (length(f.list.matches) == 0) {
    stop("No species name in common between the range maps (e.g. '",
      f.list.eco[1], "') and the validation data (e.g. '", f.list.valRM[1],
      "'). Names are matched exactly, except that '_' and spaces are the ",
      "same and a 'range_speciesKey_<key>_' prefix is ignored.", call. = FALSE)
  }
  match_msg <- sprintf(
    "%.2f%% (%d of %d) of the validation species have a range map",
    100 * length(f.list.matches) / length(f.list.valRM),
    length(f.list.matches), length(f.list.valRM)
  )

  if (isTRUE(verbose)) {
    message("-Note-")
    message(match_msg)
    message("------")
  }
  
  df.eval <- data.frame(
    species = f.list.matches,
    nbr_pres = NA,
    nbr_pres_ecoRM = NA,
    nbr_true_pres = NA,
    nbr_false_pres = NA,
    Prec_ecoRM = NA,
    Sen_ecoRM = NA,
    Spec_ecoRM = NA,
    TSS_ecoRM = NA,
    type = ecoRM_dir
  )
  
  # Process each species
  # progress: share of species done (the lines per species print above it)
  if (.progress_start("evaluate_range", length(f.list.matches), verbose)) {
    on.exit(.progress_end("evaluate_range"), add = TRUE)
  }
  for (i in seq_along(f.list.matches)) {
    if (isTRUE(verbose)) .progress_message(i, " Species: ", f.list.matches[i])
    
    if (is.null(mask)) {
      domain.raster <- NULL
    } else {
      domain.raster <- mask
    }
    
    # Load ecoRM raster
    key.i <- .eval_name(f.list.matches[i])
    ecoRM <- terra::rast(f.list.eco.full[eco.key == key.i])
    
    # Load validation data
    if (valData_type == "TIFF") {
      valRM <- terra::rast(f.list.valRM.full[val.key == key.i])
      # Another CRS: projected whole (not cropped to the range map) on the
      # grid of ecoRM
      if (!terra::same.crs(ecoRM, valRM)) {
        valRM <- .eval_project(valRM, ecoRM)
      }

    } else {
      valRM <- shp.files[which(val.key == key.i), ]
      valRM <- sf::st_transform(valRM, crs = terra::crs(ecoRM))
      # With a mask, the shapefile is rasterized on the mask grid
      if (!is.null(mask)) {
        valRM <- terra::rasterize(
          x = terra::vect(sf::st_transform(valRM, crs = terra::crs(mask))),
          y = mask,
          field = 1,
          background = NA
        )
      }
    }
    
    ext.e <- terra::ext(ecoRM)
    ext.v <- terra::ext(valRM)
    
    if (is.null(mask)) {

      if (isTRUE(all.equal(ext.e, ext.v))==FALSE) {
        
        combined.extent <- terra::ext(
          min(ext.e[1], ext.v[1]),
          max(ext.e[2], ext.v[2]),
          min(ext.e[3], ext.v[3]),
          max(ext.e[4], ext.v[4])
        )
        domain.raster <- terra::extend(ecoRM, combined.extent)

        if (valData_type == "SHP") {
          valRM <- terra::rasterize(
            x = valRM,
            y = domain.raster,
            field = 1,
            background = NA
          )
        }

      } else {
        if (valData_type == "SHP") {
          valRM <- terra::rasterize(
            x = valRM,
            y = ecoRM,
            field = 1,
            background = NA
          )
        }
        domain.raster <- valRM
      }

      # The no-data mask comes from valRM on the comparison grid (valRM may
      # still be on its own grid when the extents differ)
      valRM <- terra::resample(valRM, domain.raster, method = "near")
      domain.raster[] <- 0
      domain.raster[which(is.na(valRM[]))] <- NA
    }
    
    # Resample domain raster if resolution factor is provided
    if (!is.null(res_fact) && res_fact >= 1) {
      domain.raster <- terra::aggregate(
        x = domain.raster,
        fact = res_fact,
        fun = max,
        na.rm = TRUE
      )
    }
    
    # Ensure resolution and extent match
    ecoRM <- terra::resample(ecoRM, domain.raster, method = "near")
    valRM <- terra::resample(valRM, domain.raster, method = "near")
    
    if (!is.null(mask)) {
      ecoRM[is.na(domain.raster[])] <- NA
      valRM[is.na(domain.raster[])] <- NA
    }
    
    # Create a binarized ecoRM
    ecoRM.bin <- ecoRM
    ecoRM.bin[!is.na(domain.raster[])] <- 0
    ecoRM.bin[ecoRM == 1] <- 1
    
    # Reclassify validation raster: presence where value >= threshold
    val.range <- range(terra::values(valRM), na.rm = TRUE)
    if (all(is.finite(val.range)) && (val.range[1] < 0 || val.range[2] > 1)) {
      stop("Validation map of '", f.list.matches[i], "' has values outside [0, 1] (",
        signif(val.range[1], 3), " to ", signif(val.range[2], 3), "): give a 0/1 ",
        "map or a suitability map scaled to [0, 1] (see 'threshold')...")
    }
    # NA cells are not evaluated, except in presence-only maps (no value
    # below threshold) with a mask: there, NA inside the mask is an absence
    valRM.pres <- terra::ifel(valRM >= threshold, 1, 0)
    pres.only <- !any(terra::values(valRM) < threshold, na.rm = TRUE)
    if (!is.null(mask) && pres.only) {
      valRM.pres[!is.na(domain.raster[]) & is.na(valRM[])] <- 0
    }
    
    # Burn into the overlay layer with domain_raster properties
    overlay.raster <- valRM.pres * 2 + ecoRM.bin
    overlay.raster[is.na(domain.raster[])] <- NA 
    
    names(overlay.raster) <- f.list.matches[i]
    overlay.list[[i]] <- overlay.raster
    
    # Evaluate presence and absence
    df.eval$nbr_pres[i] <- sum(overlay.raster[] %in% c(2,3), na.rm = TRUE)
    df.eval$nbr_pres_ecoRM[i] <- sum(overlay.raster[] %in% c(1,3), na.rm = TRUE)
    df.eval$nbr_true_pres[i] <- sum(overlay.raster[] == 3, na.rm = TRUE)
    df.eval$nbr_false_pres[i] <- sum(overlay.raster[] == 1, na.rm = TRUE)
    nbr.abs <- sum(overlay.raster[] %in% c(0, 1), na.rm = TRUE)
    nbr.true.abs <- sum(overlay.raster[] == 0, na.rm = TRUE)
    if (nbr.abs == 0) {
      warning(f.list.matches[i], ": no absences in the validation data; Spec ",
        "and TSS are NaN. Give a mask to define absences.", call. = FALSE)
    }

    df.eval$Prec_ecoRM[i] <-
      df.eval$nbr_true_pres[i] /
        (df.eval$nbr_true_pres[i] + df.eval$nbr_false_pres[i])
    df.eval$Sen_ecoRM[i] <-
      df.eval$nbr_true_pres[i] / df.eval$nbr_pres[i]
    df.eval$Spec_ecoRM[i] <-
      nbr.true.abs / nbr.abs
    df.eval$TSS_ecoRM[i] <-
      df.eval$Sen_ecoRM[i] + df.eval$Spec_ecoRM[i] - 1
    
    # Plot the overlay raster
    if (isTRUE(print_map)) {
      
      if (!dir.exists(file.path(root_dir, "eval_output"))) {
        dir.create(file.path(root_dir, "eval_output"))
      }
      
      aspect.r <- terra::nrow(overlay.raster) / terra::ncol(overlay.raster)
      colors <- c("gray", "red", "blue", "purple")
      breaks <- c(-0.5, 0.5, 1.5, 2.5, 3.5)
      
      grDevices::pdf(file = file.path(root_dir,"eval_output",
        paste0("Evaluation_map_", f.list.matches[i], ".pdf")),
        height = (11 * aspect.r)+3, width = 11
      )
      terra::plot(
        overlay.raster,
        col = colors,
        breaks = breaks,
        legend = FALSE,
        main = paste0(
          "Overlay validation RM and ecoRM - ", "Species: ",
          f.list.matches[i],"\n", 
          "Precision (TP/[TP+FP]) = ",
          round(df.eval$Prec_ecoRM[i], digits = 2)," & ", 
          "Sensitivity (TP/[TP+FA]) = ",
          round(df.eval$Sen_ecoRM[i], digits = 2)),
        las = 1
      )
      
      # Adding a legend
      graphics::legend("bottomright",
        legend = c(
          "Abs in both (TA)",
          "Pres in ecoRM only (FP)",
          "Pres in valRM only (FA)",
          "Pres in both (TP)"
        ),
        fill = colors,
        bg = NA,
        box.col = NA,
        inset = c(0,0.1)
      )
      grDevices::dev.off()
    }
    .progress_tick("evaluate_range")
  }
  .progress_end("evaluate_range")

  if (isTRUE(verbose)) {
    message(
      "Cross-species mean Prec & Sensitivity: ",
      round(
        mean(rowMeans(df.eval[, c("Prec_ecoRM", "Sen_ecoRM")], na.rm = TRUE)),
        digits = 2)
    )
  }
  
  if (isTRUE(verbose) && isTRUE(print_map)) {
    message("### Maps have been saved to: ",
      file.path(root_dir, "eval_output"), " ###")
  }
  
  output <- list(df_eval = df.eval, overlay_list = overlay.list)
  return(output)
}

# Species name used for matching: '_' and spaces are the same
.eval_name <- function(x) gsub("[_ ]+", " ", trimws(x))

# Validation raster in another CRS: projected whole (not cropped to ecoRM)
# onto ecoRM's own grid, extended to cover it, then trimmed of its empty
# margins (NA cells are not evaluated). Bilinear, as terra::project() did
# before, then binarized at 'threshold'.
.eval_project <- function(valRM, ecoRM, method = "bilinear") {
  ext.p <- terra::ext(terra::project(terra::as.polygons(terra::ext(valRM),
    crs = terra::crs(valRM)), terra::crs(ecoRM)))
  tmpl <- terra::extend(terra::rast(ecoRM), terra::union(ext.p, terra::ext(ecoRM)),
    snap = "out")
  out <- terra::project(valRM, tmpl, method = method)
  # cells within ecoRM's extent exactly as projected onto ecoRM itself
  # (GDAL's approximations depend on the output extent)
  out <- terra::merge(terra::project(valRM, ecoRM, method = method), out)
  if (any(!is.na(terra::values(out)))) out <- terra::trim(out)
  out
}
