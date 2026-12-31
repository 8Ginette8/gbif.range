# Part 1: GBIF Retrieval, Taxonomy, and Filtering

## Transparent setup

``` r

knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5,
  purl = FALSE
)

ext_file <- function(...) {
  path <- system.file("extdata", ..., package = "gbif.range")
  if (nzchar(path)) {
    return(path)
  }
  normalizePath(file.path("..", "inst", "extdata", ...), mustWork = TRUE)
}

library(gbif.range)
```

## Scope

This vignette covers the package components that sit upstream of range
inference:

- [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)
  to inspect the GBIF backbone taxon concept and synonym set,
- [`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md)
  to gauge likely download size,
- [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  to retrieve occurrences by occurrence search, grid (density map) or
  GBIF download,
- [`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md)
  to thin or aggregate occurrences for downstream work,
- [`make_tiles()`](https://8ginette8.github.io/gbif.range/reference/make_tiles.md)
  to build explicit GBIF geometry tiles,
- [`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md)
  to turn one or more downloads into a citable GBIF-derived DOI.

The examples below follow a practical sequence that works well in real
analyses: resolve taxonomy first, estimate likely download size second,
and only then choose the most appropriate retrieval strategy for the
spatial scale and record volume of the analysis.

## Why taxonomy comes first

In `gbif.range`, taxonomy is not an afterthought. The package uses the
GBIF backbone to decide which accepted taxon concept a query refers to
and which synonyms belong to that concept.

This is why
[`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)
is often the best first step:

``` r

tax <- get_status("Cypripedium calceolus", level = "children")
tax
```

When `level = "children"`, the output is deliberately close to the logic
used by
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md):
it returns the accepted name and the synonyms that are actually used for
occurrence retrieval, i.e., including subspecies and variety. While
`level = "accepted"` is only exploratory and strictly keeps species
level names. When `level = "all"`, additional related names are also
included for taxonomic inspection, but those extra names are not used to
download occurrences.

The practical consequence is important:
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
harmonizes the query to the accepted GBIF taxon key, but the returned
occurrence table still preserves both record-level and accepted-name
fields.

## Count before download

For broad extents or common taxa, a quick count helps you decide whether
a direct retrieval is appropriate:

``` r

get_gbif_count("Panthera tigris", search = TRUE)
```

The count is taken the same way as in
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md):
the second number (records kept by the requested filters) is the one
`get_gbif(method = "auto")` compares with its thresholds, so with the
same `geo` it tells you which retrieval method will be picked (see
[Choosing a retrieval method](#choosing-a-retrieval-method)). It is
particularly useful if you need to decide between:

- a direct
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  call by occurrence search (up to 80,000 records, no GBIF account),
- grid mode (one point per occupied ~10 km cell, for many records at
  coarse grain),
- a GBIF download (any number of records, GBIF account needed),
- or a downloaded GBIF export that will later be processed with the
  disk-based batch workflow described in Part 3:
  [`vignette("large-downloaded-gbif-tables", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/large-downloaded-gbif-tables.md).

In practice, this is the quickest way to decide whether a direct
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
call remains convenient or whether the project has crossed into the
“download first, process on disk later” regime.

## Strict versus permissive name matching

An important distinction is controlled by `search`. With
`search = TRUE`,
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
expects a GBIF backbone match for the focal taxon concept. With
`search = FALSE`, the function becomes more permissive and can return
records for fuzzy matches or higher-rank names. Let’s do a quick test
with
[`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md),
as it behaves the same way as
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md):

``` r

get_gbif_count("Panthera tigris", search = TRUE)      # records for the tiger concept
get_gbif_count("Panthera tigriiis", search = TRUE)    # typically no records
get_gbif_count("Panthera tigriiis", search = FALSE)   # permissive fuzzy retrieval
get_gbif_count("Acer", search = FALSE)                # higher-rank retrieval
```

For most single-species analyses the strict setting is preferable,
because it keeps the biological interpretation clear. The permissive
mode is more appropriate when the aim is exploratory retrieval, manual
inspection, or broader higher-rank data collection.

## Names shared by several species

An animal and a plant can have the same accepted name, because their
naming rules are separate. *Salix alba* is a willow and also a sea
squirt. Nothing is chosen then: the output is empty, with a message.
Give `family` (or `phylum`, `class`, `order`) to choose:

``` r

get_status("Salix alba")                          # empty, with a message
get_status("Salix alba", family = "Salicaceae")   # the willow, Salix alba L.
obs_willow <- get_gbif("Salix alba", family = "Salicaceae")
```

## GBIF retrieval with `get_gbif()`

[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
retrieves occurrences from the GBIF occurrence search API, the GBIF
density maps, or a GBIF download
([`rgbif::occ_download()`](https://docs.ropensci.org/rgbif/reference/occ_download.html);
Chamberlain et al. 2022). The main package contribution is that it
combines taxonomic harmonization, a retrieval method suited to the
number of records and the study grain, and a practical sequence of
post-download filters, custom and via `CoordinateCleaner` (Zizka et
al. 2019) in one function. The retrieval workflow originates from
Chauvier et al. (2021, *Ecological Monographs*).

``` r

# Global tiger occurrences with the default filters. With grain = 100 km,
# method = "auto" uses the occurrence search up to 10,000 records, grid above.
obs_tiger <- get_gbif(
  "Panthera tigris",
  grain = 100,
  basis = c('OBSERVATION', 'HUMAN_OBSERVATION', 'MACHINE_OBSERVATION',
    'OCCURRENCE', 'MATERIAL_CITATION', 'MATERIAL_SAMPLE','LITERATURE'),
  establishment = c('native','casual','released','reproducing',
    'established','colonising','invasive','widespreadInvasive',
    'spreading','naturalized'),
  time_period = c(1950, 3000)
)

# Method used ("search" or "grid")
attr(obs_tiger, "method")

# Inspect the accepted name and synonym mapping used internally.
get_status("Panthera tigris", level = "children")
```

Only the bounding box of `geo` is used, whatever the method: records
outside a polygon `geo` are not removed, so clip the output if needed.

On top of the desired geographic extent (`geo`), the arguments most
often worth adjusting are:

- `grain`, which filters by coordinate uncertainty and decimal
  precision,
- `basis` and `establishment`, which control the allowed record types,
- `time_period`, if the analysis targets a defined time window,
- `method`, if you want a given retrieval method rather than the
  automatic choice (next section).

These arguments have different roles. `grain` is the main
spatial-quality filter, and it also steers the automatic choice of
method. `basis`, `establishment`, and related arguments define which
kinds of records are biologically acceptable. `method` decides how
records are retrieved from GBIF.

## Choosing a retrieval method

[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
has four retrieval methods, set with `method`:

| `method` | What you get | Limit | GBIF account | Filters |
|----|----|----|----|----|
| `"search"` | every record | 80,000 records | no | all |
| `"grid"` | one point per occupied ~10 km cell, record count in column `n` | none | no | taxon, `basis`, `time_period`, `geo` only |
| `"download"` | every record, with a GBIF DOI | none | yes | all |
| `"auto"` (default) | one of the above, from the record count and `grain` |  | only if it picks download |  |

With `method = "auto"`, records are first counted within `geo`:

| `grain`                           | search up to   | above that   |
|-----------------------------------|----------------|--------------|
| \>= 10 km (default `grain = 100`) | 10,000 records | `"grid"`     |
| \< 10 km                          | 80,000 records | `"download"` |

Grid mode needs the `protolite` package; without it, `"auto"` uses the
search.

The idea is that at coarse grain a ~10 km cell is finer than the range
map, so grid mode loses little and is much faster than retrieving every
record; at fine grain, cells are too coarse, so every record is needed
and large queries go through a GBIF download. The chosen method is
printed and stored in `attr(x, "method")`. You can always set the method
yourself: for example `method = "search"` for a species with 30,000
records at coarse grain, if the record-level filters matter more to you
than the speed.

In grid mode, record-level filters (`duplicates`, `centroids`,
coordinate uncertainty from `grain`, …) cannot apply, because GBIF
returns cells, not records;
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
warns if you changed one of them.
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
and
[`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md)
accept grid outputs like any other
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
output.

### Occurrence search

`method = "search"` needs no GBIF account. Above 10,000 records, the
query is split into spatial windows built from the species’ GBIF density
map, and pages are requested two at a time. Search is limited to 80,000
records, to keep it reasonably fast: above that,
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
stops (or returns an empty result with `error_skip = TRUE`) and suggests
grid or download.

### GBIF download

`method = "download"` submits one GBIF download request
([`rgbif::occ_download()`](https://docs.ropensci.org/rgbif/reference/occ_download.html)),
waits for it, and imports the result. It requires a GBIF account;
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
checks the credentials before any request. Credentials can be supplied
directly as arguments or stored as environment variables (`GBIF_USER`,
`GBIF_PWD`, `GBIF_EMAIL`):

``` r

# Option 1: pass credentials directly
obs_tiger <- get_gbif(
  "Panthera tigris",
  method = "download",
  occ_download_user  = "my_gbif_username",
  occ_download_pwd   = "my_gbif_password",
  occ_download_email = "my@email.com"
)

# Option 2: store credentials as environment variables (recommended)
Sys.setenv(GBIF_USER  = "my_gbif_username")
Sys.setenv(GBIF_PWD   = "my_gbif_password")
Sys.setenv(GBIF_EMAIL = "my@email.com")

# Download
obs_tiger <- get_gbif("Panthera tigris", method = "download")

# The download key and its DOI are kept with the output
attr(obs_tiger, "download_key")
attr(obs_tiger, "download_doi")
```

All filters apply to downloads. The `establishment` filter is applied by
GBIF in the download request (same rule as for search: selected values
or no value), because the download format has no `degreeOfEstablishment`
column; for the same reason, `acceptedScientificName`,
`acceptedTaxonKey`, `country`, `taxonomicStatus` and
`degreeOfEstablishment` are `NA` in download outputs.

GBIF queues download requests, so a download is usually slower than a
search for species with few records, but it has no record limit and
comes with a citable DOI. The former argument
`should_use_occ_download = TRUE` was removed in 2.0.0: use
`method = "download"`.

## A terrestrial large-extent example

*Bison bison* is a good example of a case where record volume becomes a
practical constraint. Count first, then let
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
choose, or choose yourself:

``` r

# How many records?
get_gbif_count("Bison bison")

# Automatic choice: with the default grain = 100 km, search up to 10,000
# records, grid above
obs_bison <- get_gbif("Bison bison")
attr(obs_bison, "method")

# Grid mode explicitly: one point per occupied ~10 km cell, count in column 'n'
obs_bison_grid <- get_gbif("Bison bison", method = "grid")
head(obs_bison_grid)

# Inspect the internal get_gbif() logic and all related names.
get_status("Bison bison", level = "all")
```

This is exactly the kind of analysis where
[`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md)
is useful upstream. If the expected volume is extremely large and the
project targets many taxa, the disk-based workflow in Part 3:
[`vignette("large-downloaded-gbif-tables", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/large-downloaded-gbif-tables.md)
is usually the more scalable choice.

## Post-download thinning with `obs_filter()`

The package also includes a lightweight grid-based thinning helper. This
is useful when many records fall into the same grid cell and you want
one retained observation per species per cell before a downstream
analysis.

The example below uses the bundled offline GBIF-style example table
rather than a live web query.

``` r

# Set
occ_raw <- utils::read.delim(
  ext_file("occ_example_4sps.csv"),
  sep = "\t",
  stringsAsFactors = FALSE
)
occ_raw$input_search <- occ_raw$species
occ_gbif <- getGBIF(occ_raw)

# Build a coarse grid that spans the example records.
grid <- terra::rast(
  xmin = min(occ_gbif$decimalLongitude) - 1,
  xmax = max(occ_gbif$decimalLongitude) + 1,
  ymin = min(occ_gbif$decimalLatitude) - 1,
  ymax = max(occ_gbif$decimalLatitude) + 1,
  resolution = 10,
  crs = "EPSG:4326"
)

# Keep at most one record per species and grid cell.
obs_thin <- obs_filter(occ_gbif, grid)
head(obs_thin)
#>           Species        x         y
#> 1 Crocuta crocuta 34.23704  -0.99994
#> 2 Crocuta crocuta 24.23704 -20.99994
#> 3 Crocuta crocuta 44.23704   9.00006
#> 4 Crocuta crocuta 24.23704 -10.99994
#> 5 Crocuta crocuta 34.23704 -20.99994
#> 6 Crocuta crocuta 14.23704 -20.99994
```

This kind of thinning does not replace ecological cleaning or taxonomic
checks, but it can be a useful way to reduce local clustering before
plotting or model calibration.

Dense clusters of records can easily dominate visual inspection or
downstream calibration even when they add little new geographic
information, so this kind of lightweight aggregation is often worth
doing early.

## Explicit tiling workflows

[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
builds its own search windows, so
[`make_tiles()`](https://8ginette8.github.io/gbif.range/reference/make_tiles.md)
is not needed for it.
[`make_tiles()`](https://8ginette8.github.io/gbif.range/reference/make_tiles.md)
is available when you want to create GBIF-ready geometry tiles yourself:

``` r

tiles <- make_tiles(terra::ext(-20, 40, 0, 60), ntiles = 5)
tiles[[1]]
```

This is mostly useful for custom `rgbif` workflows or explicit
diagnostics of how an extent is being subdivided.

## Reproducible GBIF citation

[`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md)
returns one citable DOI for one or more
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
outputs, whatever their method: it wraps
[`rgbif::derived_dataset()`](https://docs.ropensci.org/rgbif/reference/derived_dataset.html)
to register a GBIF-derived dataset. With exactly one download output
among the inputs, the derived dataset links back to its download DOI
(also kept in `attr(x, "download_doi")`). This requires GBIF
credentials, a title, a description, and a source URL pointing to the
workflow documentation:

``` r

# Need GBIF Credentials
doi_result <- get_doi(
  gbifs       = obs_tiger,
  title       = "Panthera tigris GBIF occurrences for range mapping",
  description = "GBIF occurrence records for Panthera tigris retrieved with gbif.range.",
  source_url  = "https://github.com/8Ginette8/gbif.range",
  user        = "my_gbif_username",
  pwd         = "my_gbif_password"
)
doi_result
```

For a derived dataset,
[`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md)
counts records per source dataset — from the `datasetKey` column of
search and download outputs, or from `attr(x, "datasets")` of grid
outputs — and passes that summary to
[`rgbif::derived_dataset()`](https://docs.ropensci.org/rgbif/reference/derived_dataset.html).
Outputs of different methods can be combined in one call. This is a
small function, but it is scientifically important because it improves
traceability and citation of the exact GBIF-derived datasets used in an
analysis

## Take-home message

The GBIF-facing side of `gbif.range` is built around a clear sequence:

1.  inspect the GBIF backbone taxon concept with
    [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md),
2.  count likely record volume with
    [`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md),
3.  retrieve filtered occurrences with
    [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
    — by occurrence search, grid or GBIF download, chosen automatically
    from the record count and `grain` (`method = "auto"`) or set with
    `method`,
4.  optionally thin or aggregate them with
    [`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md),
5.  cite the resulting GBIF-derived datasets with
    [`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md).

That sequence keeps taxonomic interpretation, record selection, and
reproducibility visible before range inference begins.

## References

Chamberlain, S., Oldoni, D., & Waller, J. (2022). rgbif: interface to
the global biodiversity information facility API.
<https://doi.org/10.5281/zenodo.6023735>

Chauvier, Y., Thuiller, W., Brun, P., Lavergne, S., Descombes, P.,
Karger, D. N., Renaud, J., & Zimmermann, N. E. (2021). Influence of
climate, soil, and land cover on plant species distribution in the
European Alps. *Ecological Monographs*, 91(2), e01433.
<https://doi.org/10.1002/ecm.1433>

Zizka, A., Silvestro, D., Andermann, T., Azevedo, J., Duarte Ritter, C.,
Edler, D., … Antonelli, A. (2019). CoordinateCleaner: Standardized
cleaning of occurrence records from biological collection databases.
*Methods in Ecology and Evolution*, 10(5), 744–751.
<https://doi.org/10.1111/2041-210X.13152>
