# Robustness of a Range Map to Resampling

Rebuild a
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
map from subsets of its occurrence data and measure how stable it is:
the share of the range that every rebuilt map agrees on, and how often
each cell is included.

## Usage

``` r
robustness_range(
  range_object = NULL,
  cv = "random-cv",
  nfolds = 5,
  nblocks = 6,
  seed = NULL,
  verbose = TRUE
)
```

## Arguments

- range_object:

  `getRange` object returned by
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md).

- cv:

  Character. How the records are split: `"random-cv"` (default) or
  `"block-cv"` (spatial blocks, as in
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)).

- nfolds:

  Numeric. Number of folds, so number of rebuilt maps; each map leaves
  one fold out: a whole number of 2 or more. Default `5`.

- nblocks:

  Numeric. Multiplier used when `cv = "block-cv"` to define the number
  of spatial blocks as `nfolds * nblocks`. Default `6` (30 blocks with 5
  folds, as in
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)).
  Each block needs at least 4 unique locations: with fewer than
  `4 * nfolds * nblocks` locations, fewer blocks are used
  (`floor(locations / 4)`, at least `nfolds`), with a message; below
  `4 * nfolds` locations, `"block-cv"` stops.

- seed:

  Optional integer. Seed for the fold assignment (random state restored
  afterwards). Default `NULL`.

- verbose:

  Logical. Should progress messages be printed? In an interactive
  session, a line `running \ 45%` shows the share of maps rebuilt; it is
  erased when done and never shown in scripts or reports.

## Value

A list with `index` (robustness index), `frequency` (`SpatRaster`:
number of rebuilt maps including each cell, `NA` outside all of them),
`nfolds`, `cv`, `locations` (number of unique locations) and `failed`
(number of rebuilds that gave no range; they count as empty maps).

## Details

The unique locations of the records (coordinates rounded to 4 decimals)
are split into `nfolds` folds. One map is rebuilt without each fold, so
every location is left out once and, with 5 folds, each map uses about
80% of the locations. The maps use the arguments stored in
`range_object` (strategy, overrides, elevation filter, ...) and are
rasters at its resolution `res`.

The robustness index is the area included in all rebuilt maps divided by
the area included in at least one (cell areas in km2). It is 1 when
every map is identical and falls as the maps disagree. In tests on IUCN
species it tracked agreement with independent maps better than
cross-validation scores with 25 records or more; with fewer, use the
jackknife of
[`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md).
Five random folds were as informative as ten and gave repeatable
indices; block folds are deterministic but slower.

The frequency map counts, for each cell, how many rebuilt maps include
it. With 5 folds, 5 means the cell is there whichever records are left
out (stable); 4 means it is lost when one fold is left out, so it
depends on those records; low values (1 or 2) are areas added only when
some records are missing, usually outside the original range. Draw the
original range on top to see the difference (see the example).

The index measures how stable the map is, not whether it is correct: a
method that always draws large areas can be very stable. Use it to spot
maps that depend on a few records, not to choose between strategies.

## See also

[`get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)()
to build the map, and
[`cv_range`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)()
for cross-validation and the jackknife.

## Examples

``` r
# \donttest{
eco_terra <- read_ecoreg("eco_terra", save_dir = tempdir())
obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")
#> |--------------------------------------------|
#> | Total number (all records)    :        305 |
#> | Kept records                  :         70 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE
#> Automatic choice: method = "search" (70 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Ailuropoda melanoleuca...
#> 70 records downloaded in 1.8 s
#> Filtering of the records with coordinates:
#> ---------------------------------------------
#>                     step removed remaining
#>          Grain filtering       7        63
#>       Duplicated records      13        50
#>          Absence records       0        50
#>          Basis selection       8        42
#>  Establishment selection       0        42
#>               Time frame       0        42
#>        Identical records       0        42
#>         Raster centroids       0        42
#> Initial records         : 70
#> Total removed           : 28
#> Final records (XY)      : 42
#> ---------------------------------------------
#> Final records (no XY)   : 0
if (gbif_have(eco_terra, obs_am)) {
  # Undated records are kept by get_gbif() by default; for the panda they
  # are doubtful (old or misplaced), so leave them out here
  obs_am <- obs_am[!is.na(obs_am$year), ]
  range_panda <- get_range(obs_am, eco_terra, "ECO_NAME")
  rb <- robustness_range(range_panda, seed = 1)
  print(rb$index)
  terra::plot(rb$frequency,
    main = "Number of rebuilt maps including each cell (out of 5)")
  # Original range on top
  terra::plot(range_panda$rangeOutput, add = TRUE, border = "red", lwd = 2)
}
#> ## Start of computation for species: Ailuropoda melanoleuca ###
#> 29 locations; 1 outside the ecoregions; 2 isolated (removed); extent 757 km
#> 4 occupied ecoregion(s): buffer = 3, fill = 1
#> ## End of computation for species: Ailuropoda melanoleuca ###
#> Robustness index: 0.39 (5 maps, random-cv, 29 unique locations)
#> [1] 0.3904609

# }
```
