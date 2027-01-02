# Download and Filter GBIF Occurrences for Spatial Analyses

Downloads occurrence records from GBIF for a focal taxon, resolving the
input name against the GBIF backbone taxonomy and querying by accepted
taxon key — thereby capturing records linked to synonyms and
infra-specific taxa (subspecies, varieties) in the same way as the GBIF
website. Four retrieval methods are available: `method = "search"`
(occurrence search, up to 80,000 records, no GBIF account needed),
`method = "download"` (any number of records; needs a GBIF account and
returns a citable DOI), `method = "grid"` (one point per occupied ~10 km
cell, for very large queries at coarse grain), and `method = "auto"`
(default), which picks one of these from the number of records and the
study `grain`. A series of filters can be applied to clean records for
spatial analyses and range mapping.

## Usage

``` r
get_gbif(
  sp_name = NULL,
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
  basis = c("OBSERVATION", "HUMAN_OBSERVATION", "MACHINE_OBSERVATION", "OCCURRENCE",
    "MATERIAL_CITATION", "MATERIAL_SAMPLE", "LITERATURE"),
  establishment = c("native", "casual", "released", "reproducing", "established",
    "colonising", "invasive", "widespreadInvasive", "spreading", "naturalized"),
  add_infos = NULL,
  time_period = c(1000, 3000),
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
  ...
)
```

## Arguments

- sp_name:

  Character. String with the species name. Scientific names at
  genus-species level are expected; fuzzy matching is available when
  `search = FALSE`.

- search:

  Logical. If `TRUE` (default), use a strict GBIF backbone search and
  keep only species-, subspecies-, or variety-level matches. If `FALSE`,
  use a more permissive search and optionally rely on `rank`, `phylum`,
  `class`, `order`, and `family` to resolve ambiguous matches.

- rank:

  Character. String giving the preferred rank to keep: `"SPECIES"`,
  `"SUBSPECIES"`, or `"VARIETY"`. When `NULL`, rank priority is inferred
  from `sp_name`.

- phylum:

  Optional character. Phylum used to disambiguate alternative GBIF
  matches. Particularly useful for hemihomonyms.

- class:

  Optional character. Class used to disambiguate alternative GBIF
  matches.

- order:

  Optional character. Order used to disambiguate alternative GBIF
  matches.

- family:

  Optional character. Family used to disambiguate alternative GBIF
  matches.

- conf_match:

  Numeric. Confidence threshold between 0 and 100 for the GBIF backbone
  match. Default is `80`.

- geo:

  Spatial object. Used to restrict the query extent. Accepted classes
  are `Extent`, `SpatExtent`, `SpatialPolygons`,
  `SpatialPolygonsDataFrame`, `SpatVector`, and `sf`. The default `NULL`
  queries the whole globe. Only the bounding box of `geo` is used, for
  every method (as in earlier versions): records are counted and
  retrieved within the box, and records outside a polygon are not
  removed. To keep only records inside a polygon, clip the output
  yourself, e.g. with
  [`terra::is.related()`](https://rspatial.github.io/terra/reference/relate.html).

- has_xy:

  Logical. If `TRUE` (default), keep only records with coordinates. If
  `FALSE`, keep only records without coordinates. If `NULL`, keep all
  records.

- spatial_issue:

  Logical. If `FALSE` (default), keep only records without geospatial
  issues. If `TRUE`, keep only records with geospatial issues. If
  `NULL`, keep all records.

- grain:

  Numeric. Study grain in kilometers. Default is `100`. The value is
  used to filter records by `coordinateUncertaintyInMeters` and by the
  number of reported coordinate decimals.

- duplicates:

  Logical. Should duplicate records be kept? Default is `FALSE`.

- absences:

  Logical. Should absence records be kept? Default is `FALSE`.

- basis:

  Character. Vector of accepted `basisOfRecord` values. Default excludes
  specimen-based records (e.g. herbarium sheets, museum specimens) and
  records of unknown basis. See **Details** for the full list of
  accepted values, and a note on why `"MATERIAL_SAMPLE"` can be
  misleading.

- establishment:

  Character. Vector of accepted `degreeOfEstablishment` values. Default
  keeps native and broadly established records; records lacking this
  field are always kept regardless of the selected values. See
  **Details** for the full list of accepted values.

- add_infos:

  Optional character. Additional GBIF occurrence fields to append to the
  default output columns. See **Details** for the default columns and
  where to find all available GBIF field names.

- time_period:

  Numeric. Year range to retain. Default is `c(1000, 3000)`. Records
  with missing years are kept.

- identic_xy:

  Logical. Should records with identical longitude-latitude pairs be
  kept? Default is `FALSE`.

- wConverted_xy:

  Logical. Should records that appear to be incorrectly converted from
  degree-minute notation be kept? Default is `TRUE`. If `FALSE`, an
  approximate version of
  [`CoordinateCleaner::cd_ddmm()`](https://ropensci.github.io/CoordinateCleaner/reference/cd_ddmm.html)
  is applied.

- centroids:

  Logical. Should records located on raster centroids be kept? Default
  is `FALSE`. If `FALSE`,
  [`CoordinateCleaner::cd_round()`](https://ropensci.github.io/CoordinateCleaner/reference/cd_round.html)
  is used.

- ntries:

  Numeric. Number of download attempts before giving up after GBIF or
  `rgbif` errors. Default is `10`.

- error_skip:

  Logical. If `TRUE`, return an empty result with a warning (shown
  whatever `verbose`) when a GBIF request still fails after `ntries`
  attempts. If `FALSE`, stop with the same message.

- occ_samp:

  Removed in 2.0.0 (it kept the first records of each tile, not a random
  sample). Giving it stops with a message; use `method = "grid"` for
  species with many records.

- should_use_occ_download:

  Removed in 2.0.0. Giving it stops with a message; use
  `method = "download"` instead of `TRUE`.

- occ_download_user:

  Character. GBIF username, needed when the method is `"download"`. If
  `NULL`, the environment variable `GBIF_USER` is used.

- occ_download_pwd:

  Character. GBIF password (or `GBIF_PWD`).

- occ_download_email:

  Character. GBIF email address (or `GBIF_EMAIL`).

- verbose:

  Logical. Should progress messages be printed? Default is `TRUE`. In an
  interactive session, a line `running \ 45%` shows the share of records
  received (search) or of map tiles received (grid); it is erased when
  done and never shown in scripts or reports.

- method:

  Character. Retrieval method: `"auto"` (default), `"search"`,
  `"download"` or `"grid"`. See **Methods**.

- ...:

  Additional arguments passed to
  [`CoordinateCleaner::cd_round()`](https://ropensci.github.io/CoordinateCleaner/reference/cd_round.html)
  (e.g. `T1`, `test`); any other name stops with an error.

## Value

A `getGBIF` object (a data.frame subclass) containing the requested
occurrence data (for `"grid"`: `input_search`, `decimalLongitude`,
`decimalLatitude` and `n`). Attributes: `method` (the method used),
`filter_log` (rows removed at each filtering step), `no_xy` (records
without coordinates), `datasets` (grid: contributing datasets and their
record counts), `download_key` and `download_doi` (download).

Taxonomic harmonization is reflected in the output columns rather than
by replacing all names with a single accepted label. In particular,
`scientificName` stores the record-level GBIF name, whereas
`acceptedScientificName`, `acceptedTaxonKey`, and `taxonomicStatus`
expose the accepted GBIF interpretation used by the query.

## Details

The function follows the same taxonomic matching logic used by the GBIF
website. Internally, the input name is first resolved against the GBIF
backbone taxonomy. If the matched name is a synonym, the download uses
the corresponding accepted GBIF taxon key rather than the synonym key
itself.

Querying by accepted taxon key means that occurrence records linked to
infra-specific taxa (subspecies, varieties) under that accepted name are
also retrieved, mirroring GBIF website behaviour. The `acceptedTaxonKey`
and `scientificName` columns in the output therefore reflect the
original GBIF record-level assignment and may refer to a subspecies or
variety rather than the species-level input name. Use
`get_status(children = TRUE)` beforehand to inspect which infra-specific
keys fall under the queried taxon concept.

The output preserves the original GBIF taxonomic fields for each record
rather than rewriting them to a single accepted name. In particular,
`scientificName` stores the record-level GBIF name, while
`acceptedScientificName`, `acceptedTaxonKey`, and `taxonomicStatus`
reflect the harmonized taxon concept used for the query.

**basis**: available values (old and new GBIF vocabulary) are
`"OBSERVATION"`, `"HUMAN_OBSERVATION"`, `"MACHINE_OBSERVATION"`,
`"MATERIAL_CITATION"`, `"MATERIAL_SAMPLE"`, `"PRESERVED_SPECIMEN"`,
`"FOSSIL_SPECIMEN"`, `"LIVING_SPECIMEN"`, `"LITERATURE"`, `"UNKNOWN"`,
and `"OCCURRENCE"`. The default setting removes specimen-based records
and records of unknown basis. See
([here](https://docs.gbif.org/course-data-use/en/basis-of-record.html))
for a description of each category.

Records linked to non-taxonomic backbone entries (e.g., BOLD barcode
sequences) are typically registered under
`basisOfRecord = "MATERIAL_SAMPLE"`. These sequence-based, bulk, or
environmental DNA (eDNA) records may reflect the physical collection
site rather than the precise microhabitat. However, this spatial
imprecision is not critical as the package is aimed to operate at
macro-ecological scales where local site-level offsets do not alter the
broader range estimations.

**establishment**: available `degreeOfEstablishment` values are
`"native"`, `"casual"`, `"released"`, `"reproducing"`, `"established"`,
`"colonising"`, `"invasive"`, `"widespreadInvasive"`, `"spreading"`,
`"naturalized"`, `"managed"`, `"captive"`, `"cultivated"`,
`"unestablished"`, and `"failing"`. The default keeps native and
free-living (casual to naturalized) records; records with no
`degreeOfEstablishment` information are always kept regardless of the
selected values. See
([here](https://dwc.tdwg.org/list/#dwc_degreeOfEstablishment)) for a
description of each category. With `method = "download"`, this filter is
applied by GBIF in the download request (same rule: selected values or
no value), because the download format has no `degreeOfEstablishment`
column; the `filter_log` therefore shows 0 records removed at the
establishment step.

**add_infos**: the default output always includes `"taxonKey"`,
`"scientificName"`, `"acceptedTaxonKey"`, `"acceptedScientificName"`,
`"individualCount"`, `"decimalLatitude"`, `"decimalLongitude"`,
`"basisOfRecord"`, `"coordinateUncertaintyInMeters"`, `"countryCode"`,
`"country"`, `"year"`, `"datasetKey"`, `"institutionCode"`,
`"publishingOrgKey"`, `"taxonomicStatus"`, `"taxonRank"`, and
`"degreeOfEstablishment"`. Any additional field name accepted by the
GBIF occurrence API can be requested via `add_infos`; see the full list
([here](https://www.gbif.org/developer/occurrence)). With
`method = "download"`, `"acceptedScientificName"`, `"acceptedTaxonKey"`,
`"country"`, `"taxonomicStatus"` and `"degreeOfEstablishment"` are `NA`:
GBIF's download format (SIMPLE_CSV) does not include them. The same
holds for any `add_infos` field that SIMPLE_CSV does not include (e.g.
`"habitat"`).

**Methods**:

- `"search"`: records from the GBIF occurrence search API. Above 10,000
  records, the query is split into spatial windows of at most 10,000
  records each, built from the species' GBIF density map (one request).
  The map only counts records with coordinates and without geospatial
  issues, so it is used only with the defaults `has_xy = TRUE` and
  `spatial_issue = FALSE` and when protolite is installed; otherwise the
  windows are found with repeated `occ_count()` calls, as in earlier
  versions (slower). With `has_xy` not `TRUE` the query is not split
  (records without coordinates lie in no window) and is paged whole,
  which is slower for many records. Two pages are requested at a time,
  and one at a time after GBIF answers "too many requests". Search is
  limited to 80,000 records, to keep it reasonably fast: above that, use
  `"grid"` or `"download"`. All filters apply.

- `"download"`: one GBIF download
  ([`rgbif::occ_download()`](https://docs.ropensci.org/rgbif/reference/occ_download.html)).
  Needs a GBIF account; the download key and DOI are kept as attributes
  and returned by
  [`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md).
  All filters apply.

- `"grid"`: one point per occupied ~10 km cell of the GBIF density map
  (zoom 3), with the number of records in column `n`. Only the taxon,
  `basis`, `time_period` and `geo` are applied (by GBIF; with
  `time_period`, records without a year are left out, unlike `"search"`
  and `"download"`, which keep them); record-level filters (e.g.
  `duplicates`, `centroids`, coordinate uncertainty) cannot apply, and a
  warning names those changed from their default. Contributing datasets
  are kept in `attr(x, "datasets")` for
  [`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md).
  Needs the protolite package. At fine grain, a cell may hold records
  only precise to 10 km or more: use `"download"` there.

- `"auto"`: records are counted within the `geo` box. With `grain`
  \\\ge\\ 10 km, `"search"` up to 10,000 records and `"grid"` above;
  with `grain` \< 10 km, `"search"` up to 80,000 records and
  `"download"` above (with no GBIF account, the function stops with a
  message, or returns an empty result if `error_skip = TRUE`). If
  protolite is not installed, `"search"` is used instead of `"grid"` up
  to 80,000 records, with a message (slower; above 80,000 records the
  function asks to install it). With `has_xy` not `TRUE`, records
  without coordinates cannot be gridded or split by area: `"search"` up
  to 80,000 records and `"download"` above, at any grain. The chosen
  method is printed and stored in `attr(x, "method")`. Why: search is
  fast for a few thousand records but slow for many. At a grain of 10 km
  or more, ~10 km cells are as fine as the study needs, so grid gives
  the same range in seconds. Below 10 km, cells are too coarse, so the
  records themselves are needed, and download is the fastest way to get
  many of them.

Post-download filtering can remove records outside the study extent,
duplicated coordinates, absences, unwanted bases of record, records with
low spatial precision, suspicious coordinate conversions, and
raster-centroid records. The `grain` argument controls both
coordinate-uncertainty filtering and the minimum number of coordinate
decimals that must be reported.

Decimal filtering follows these thresholds:  

- if 110 km \> `grain` \\\ge\\ 11 km, coordinates with at least 1
  decimal are kept  

- if 11 km \> `grain` \\\ge\\ 1100 m, coordinates with at least 2
  decimals are kept  

- if 1100 m \> `grain` \\\ge\\ 110 m, coordinates with at least 3
  decimals are kept  

- if 110 m \> `grain` \\\ge\\ 11 m, coordinates with at least 4 decimals
  are kept  

- if 11 m \> `grain` \\\ge\\ 1.1 m, coordinates with at least 5 decimals
  are kept

## References

Chauvier, Y., Thuiller, W., Brun, P., Lavergne, S., Descombes, P.,
Karger, D. N., ... & Zimmermann, N. E. (2021). Influence of climate,
soil, and land cover on plant species distribution in the European Alps.
Ecological Monographs, 91(2), e01433.
[doi:10.1002/ecm.1433](https://doi.org/10.1002/ecm.1433)

Chamberlain, S., Oldoni, D., & Waller, J. (2022). rgbif: interface to
the global biodiversity information facility API.
[doi:10.5281/zenodo.6023735](https://doi.org/10.5281/zenodo.6023735)

Zizka, A., Silvestro, D., Andermann, T., Azevedo, J., Duarte Ritter, C.,
Edler, D., ... & Antonelli, A. (2019). CoordinateCleaner: Standardized
cleaning of occurrence records from biological collection databases.
Methods in Ecology and Evolution, 10(5), 744-751.
[doi:10.1111/2041-210X.13152](https://doi.org/10.1111/2041-210X.13152)

Hijmans, R. J. (2022). terra: Spatial Data Analysis. R package version
1.6-7. <https://CRAN.R-project.org/package=terra>

## See also

[`get_status`](https://8ginette8.github.io/gbif.range/reference/get_status.md)()
to inspect the accepted name and synonym mapping returned by GBIF; the
rgbif package for more general GBIF retrieval workflows; and the
CoordinateCleaner package for more extensive occurrence cleaning.

## Examples

``` r
# \donttest{
# Download all worldwide observations of the great panda, with:
# - 100km grain
# - after 1990
# - keeping duplicates
# - adding the name of the person who collected the panda records
obs_am <- get_gbif(
       sp_name = "Ailuropoda melanoleuca",
       grain = 100,
       duplicates = TRUE,
       time_period = c(1990,3000),
       add_infos = c("recordedBy","issue")
)
#> |--------------------------------------------|
#> | Total number (all records)    :        305 |
#> | Kept records                  :         70 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE
#> Automatic choice: method = "search" (70 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Ailuropoda melanoleuca...
#> 70 records downloaded in 1.2 s
#> Filtering of the records with coordinates:
#> ---------------------------------------------
#>                     step removed remaining
#>          Grain filtering       7        63
#>          Absence records       0        63
#>          Basis selection      16        47
#>  Establishment selection       0        47
#>               Time frame       0        47
#>        Identical records       0        47
#>         Raster centroids       0        47
#> Initial records         : 70
#> Total removed           : 23
#> Final records (XY)      : 47
#> ---------------------------------------------
#> Final records (no XY)   : 0

# Guard against an unavailable remote source
if (gbif_have(obs_am)) {

# Extract borders
countries <- terra::vect(
  system.file("extdata", "world_countries.shp", package = "gbif.range")
)

# Plot
terra::plot(countries, col = "#bcbddc")
graphics::points(
       obs_am[,c("decimalLongitude","decimalLatitude")],
       pch = 20,
       col = "#238b4550",
       cex = 4
)

}

# }
```
