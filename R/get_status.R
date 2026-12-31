### ==================================================================
### get_status
### ==================================================================
#' Retrieve Taxonomy and IUCN Status from GBIF
#'
#' Query the GBIF backbone taxonomy for a species name, report the matched
#' accepted name and synonyms, and return the associated IUCN status when
#' available.
#'
#' Use \code{get_status()} before \code{get_gbif()} when you want to inspect
#' how GBIF resolves an input name, which name is treated as the accepted
#' backbone taxon, and which synonyms are included in the taxon concept used
#' for occurrence retrieval.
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
#' @param level Character. Controls how much of the GBIF taxon concept is
#' returned. \code{"accepted"} (default) returns the accepted name and its
#' synonyms. \code{"children"} additionally includes infra-specific taxa
#' (subspecies, varieties) as \code{CHILDREN} rows, mirroring the scope of
#' \code{get_gbif()}. \code{"all"} further adds alternative name string
#' representations (orthographic variants, etc.) as \code{RELATED} rows,
#' which are not used by \code{get_gbif()} and are intended for taxonomic
#' inspection only.
#' @param verbose Logical. Should status messages be printed to the console
#' when no match is found? Default is \code{TRUE}.
#' @details When \code{level = "accepted"}, the returned rows correspond to
#' the accepted name and synonyms linked to the accepted GBIF taxon key.
#' When \code{level = "children"}, infra-specific taxa that \code{get_gbif()}
#' also retrieves are added, giving a complete picture of the occurrence
#' download scope. When \code{level = "all"}, alternative name representations
#' are further included for taxonomic review.
#'
#' IUCN Red List status is retrieved from GBIF for the accepted taxon key only.
#' GBIF does not currently store subspecies-level IUCN assessments, so the
#' \code{IUCN_status} column is uniform across all rows. Note that some
#' subspecies have independent IUCN assessments (e.g. \emph{Panthera tigris
#' sumatrae} is Critically Endangered) that are not reflected here; consult
#' the IUCN Red List directly for infra-specific status.
#' 
#' Keys are always resolved against the GBIF Backbone Taxonomy, which
#' \code{get_status()} requests explicitly. From rgbif 3.9.0 the package
#' default is the COL Extended Release, but \code{rgbif::name_usage()} and
#' IUCN Red List status remain Backbone-only, so \code{gbif_key} stays numeric.
#' @return A data frame with the columns \code{canonicalName}, \code{rank},
#' \code{gbif_key}, \code{scientificName}, \code{gbif_status},
#' \code{Genus}, \code{Family}, \code{Order}, \code{Class},
#' \code{Phylum}, \code{IUCN_status}, and \code{sp_nameMatch}. The row with
#' \code{gbif_status = "ACCEPTED"} identifies the accepted GBIF taxon concept
#' used by \code{get_gbif()}, while \code{sp_nameMatch} marks the row that most
#' closely matches the submitted input name. Additional rows carry
#' \code{gbif_status = "CHILDREN"} (infra-specific taxa, when
#' \code{level = "children"} or \code{level = "all"}) or
#' \code{gbif_status = "RELATED"} (alternative name representations, when
#' \code{level = "all"}).
#' @references 
#' Chamberlain, S., Oldoni, D., & Waller, J. (2022). rgbif: interface to the
#' global biodiversity information facility API. \doi{10.5281/zenodo.6023735}
#' @seealso \code{\link{get_gbif}}() to download occurrences for the accepted
#' taxon concept returned here; the \pkg{rgbif} package for more general
#' approaches to querying the GBIF backbone taxonomy.
#' @example inst/examples/get_status_help.R
#' @importFrom rgbif name_backbone name_usage
#' @export
get_status <- function(sp_name = NULL,
                    search = TRUE,
                    rank = NULL,
                    phylum = NULL,
                    class = NULL,
                    order = NULL,
                    family = NULL,
                    conf_match = 80,
                    level = c("accepted", "children", "all"),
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
  level <- match.arg(level)
  children <- level %in% c("children", "all")
  related  <- level %in% "all"


  ######################################################
  ### Get the status
  ######################################################


  # Empty output
  e.output <- data.frame(canonicalName = NA,
                       rank = NA,
                       gbif_key = NA,
                       scientificName = NA,
                       gbif_status = NA,
                       Genus = NA,
                       Family = NA,
                       Order = NA,
                       Class = NA,
                       Phylum = NA,
                       IUCN_status = NA,
                       sp_nameMatch = NA)

  # Name matching shared with get_gbif() (same choice of name). A failed
  # request (e.g. no connection) gives a message and the empty output.
  name_failed <- function(e) {
    message("GBIF name request failed for '", sp_name, "' (",
      conditionMessage(e), "). Check the connection and try again later.")
    e.output
  }
  bone.search <- tryCatch(.gbif_match_backbone(sp_name, search = search,
    rank = rank, phylum = phylum, class = class, order = order,
    family = family, conf_match = conf_match, verbose = verbose,
    warn_infra = TRUE), gbif_name_error = function(e) e)
  if (inherits(bone.search, "gbif_name_error")) return(name_failed(bone.search))
  if (is.null(bone.search)) return(e.output)

  tryCatch({

   # Keep original scientific name
  sc.name <- suppressWarnings(bone.search$scientificName)

  # Extract key of accepted name
  if (bone.search$status %in% "SYNONYM") {
    accep.key <- bone.search$acceptedUsageKey

  } else {
    accep.key <- bone.search$usageKey
  }

  # Extract accepted name and save it with its key in the prepared output
  syn.syn <- .gbif_name_usage(accep.key, data = "synonyms")$data
  main.dat <- .gbif_name_usage(accep.key, data = "all")$data

  # data = "all" hits /species/{key}, which already carries the key,
  # scientificName and canonicalName of the accepted usage. A separate
  # data = "name" request would fetch the same three fields again.
  accep.name <- main.dat[1, , drop = FALSE]


  # Fetch children (subspecies/varieties) only when explicitly requested
  chil.chil <- NULL
  if (children) {
    ch <- .gbif_name_usage(accep.key, data = "children")$data
    if (!is.null(ch) && nrow(ch) > 0 && "rank" %in% names(ch)) {
      ch <- as.data.frame(ch[ch$rank %in% c("SUBSPECIES", "VARIETY"), , drop = FALSE])
      if (nrow(ch) > 0) {
        # The children endpoint does not always return every name field
        for (nm in c("canonicalName", "scientificName", "key")) {
          if (!nm %in% names(ch)) ch[[nm]] <- NA_character_
        }
        chil.chil <- ch
      }
    }
  }

  # IUCN status — fetched for accepted key only
  # GBIF does not store subspecies-level IUCN status
  get_iucn <- function(key) {
    out <- try(.gbif_name_usage(key, data = "iucnRedListCategory")$data,
      silent = TRUE)
    if (inherits(out, "try-error") || is.null(out) ||
      !"category" %in% names(out) || !length(out[["category"]]) ||
      all(is.na(out[["category"]]))) "NOT_FOUND" else out[["category"]][1]
  }

  iucn <- get_iucn(accep.key)
  c.iucn <- iucn  # recycled across all rows in data.frame()

  # Avoid the canonicalName error (sometimes the column is absent wtf...)
  if (!"canonicalName" %in% colnames(main.dat)){
    accep.name$canonicalName <- NA
    syn.syn$canonicalName <- NA
    main.dat$canonicalName <- NA
  }

  # Specific columns
  c.key <- suppressWarnings(c(
    accep.key,
    syn.syn$key,
    if (children) chil.chil$key
  ))
  c.sc <- suppressWarnings(c(
    accep.name$scientificName,
    syn.syn$scientificName,
    if (children) chil.chil$scientificName
  ))
  c.can <- suppressWarnings(c(
    accep.name$canonicalName,
    syn.syn$canonicalName,
    if (children) chil.chil$canonicalName
  ))
  c.status <- c(
    "ACCEPTED",
    rep("SYNONYM",  length(suppressWarnings(syn.syn$scientificName))),
    if (children) rep("CHILDREN", if (!is.null(chil.chil)) nrow(chil.chil) else 0) else character(0)
  )

  # If related=TRUE, expand with related name string variants
  # Children are included only if children=TRUE as well
  if (related) {
    # Keys to search for related names — children only if children=TRUE
    all.key <- suppressWarnings(c(
      accep.key,
      syn.syn$key,
      main.dat$key,
      if (children && !is.null(chil.chil)) chil.chil$key
    ))
    all.key <- unique(all.key)
    all.version <-
    lapply(all.key, function(x){
      
      out <- .gbif_name_usage(x, data = "related")$data

      if (is.null(out) || nrow(out) == 0){
        return(NULL)
      
      } else {
        n.ref <- c("canonicalName", "scientificName")
        r.col <- n.ref[n.ref %in% names(out)]
        r.out <- data.frame(
          canonicalName = rep(NA,nrow(out)),
          scientificName = rep(NA,nrow(out))
        )
        r.out[,r.col] <- out[, r.col]
        return(
          data.frame(
            key = x,
            canonicalName = r.out$canonicalName,
            scientificName = r.out$scientificName
          )
        )
      }
    })

    # Extract all names
    accep.n <- suppressWarnings(
      accep.name[, c("canonicalName", "key", "scientificName")]
    )
    accep.n$key <- accep.key
    r.n <- suppressWarnings(
      unique(do.call("rbind", all.version))
    )
    if (is.null(r.n)) {
      r.n <- data.frame(key = character(0), canonicalName = character(0),
        scientificName = character(0))
    }

    # Conditions for synonymy
    syn.n <- try(
      suppressWarnings(
        syn.syn[, c("canonicalName", "key", "scientificName")]
      ), 
      silent = TRUE
    )
    if (class(syn.n)[1] %in% "try-error") {
      syn.n <- data.frame(
        canonicalName = NULL,
        key = NULL,
        scientificName = NULL
      )
    }
    all.names <- rbind(accep.n, syn.n,
                       if (children && !is.null(chil.chil)) {
                         ch <- chil.chil[, c("canonicalName", "key", "scientificName"), drop = FALSE]
                         names(ch) <- c("canonicalName", "key", "scientificName")
                         ch
                       },
                       r.n)

    # Specific columns
    c.key <- all.names$key
    c.sc <- suppressWarnings(all.names$scientificName)
    c.can <- suppressWarnings(all.names$canonicalName)
    c.status <- c(
      "ACCEPTED",
      rep("SYNONYM",  nrow(syn.n)),
      if (children) rep("CHILDREN", if (!is.null(chil.chil)) nrow(chil.chil) else 0) else character(0),
      rep("RELATED",  nrow(r.n))
    )
  }
  # (accepted, synonyms, children) — each already fetched, no extra API calls
  tax_cols <- c("key", "rank", "genus", "family", "order", "class", "phylum")

  safe_tax <- function(dat) {
    if (is.null(dat) || nrow(dat) == 0) return(NULL)
    out <- data.frame(
      matrix(NA_character_, nrow = nrow(dat), ncol = length(tax_cols),
             dimnames = list(NULL, tax_cols)),
      stringsAsFactors = FALSE
    )
    for (col in tax_cols) {
      if (col %in% names(dat)) out[[col]] <- as.character(dat[[col]])
    }
    out
  }

  tax_src <- do.call(rbind, Filter(Negate(is.null), list(
    safe_tax(main.dat[1, , drop = FALSE]),
    safe_tax(syn.syn),
    safe_tax(chil.chil)
  )))

  lookup_tax <- function(keys, col) {
    vapply(as.character(keys), function(k) {
      hit <- tax_src[!is.na(tax_src$key) & tax_src$key == k, col, drop = TRUE]
      if (length(hit) > 0 && !is.na(hit[1])) as.character(hit[1]) else NA_character_
    }, character(1))
  }

  # Extract accepted names and synonyms
  e.output <- data.frame(
    canonicalName  = c.can,
    rank           = lookup_tax(c.key, "rank"),
    gbif_key       = c.key,
    scientificName = c.sc,
    gbif_status    = c.status,
    Genus          = lookup_tax(c.key, "genus"),
    Family         = lookup_tax(c.key, "family"),
    Order          = lookup_tax(c.key, "order"),
    Class          = lookup_tax(c.key, "class"),
    Phylum         = lookup_tax(c.key, "phylum"),
    IUCN_status    = c.iucn,
    sp_nameMatch   = bone.search$matchType,
    stringsAsFactors = FALSE
  )

  # Remove duplicated & # change sp_nameMatch to know which
  # row related to the sp_name input
  e.output <- e.output[!duplicated(e.output$scientificName), ]
  e.output[e.output$scientificName %in% sc.name, "sp_nameMatch"][1] <- "INPUT"

  # In case missing match: compare normalized copies (the returned names
  # are not changed); only a stand-alone 'x' or '\u00D7' is a hybrid sign
  if (!"INPUT"%in%e.output$sp_nameMatch) {
    norm <- function(x) {
      x <- gsub("(^|\\s)[x\u00D7](\\s|$)", " \u00D7 ", x)
      x <- gsub("\\s*\u00D7\\s*", "\u00D7", x)
      gsub("\\s+", " ", trimws(x))
    }

    # Use agrep for approximate matching
    # with max.distance of 0.01 (1% difference)
    matches <- agrep(
      norm(sc.name),
      norm(e.output$scientificName),
      max.distance = 0.01,
      ignore.case = TRUE
    )

    # Assign "INPUT" to the first matched index if any found
    if (length(matches) > 0) {
      e.output$sp_nameMatch[matches[1]] <- "INPUT"
    }
  }
  return(e.output)

  }, gbif_name_error = name_failed)
}
