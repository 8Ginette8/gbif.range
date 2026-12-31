# Merge the polygons of a species range map

[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
returns one polygon per occupied ecoregion. Those polygons do not
overlap, so their areas are additive and the ecoregion origin of every
piece stays visible. `merge_range()` dissolves them into a single
polygon, or into groups given by `by`. The dissolve is kept out of
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
because collapsing the ecoregions discards the `ecoreg_name` attribute.
Rasterized output (`format = "SpatRaster"`) never needs this function.

## Usage

``` r
merge_range(x, by = NULL, format = c("SpatVector", "sf"))
```

## Arguments

- x:

  A `getRange` object returned by
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md),
  or the `SpatVector` or `sf` object held in its `rangeOutput` field.

- by:

  Character. Optional name of a field in `x` used to group the polygons:
  one feature is returned per distinct value. Note that on the default
  output of
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  this is already the case, so `by = ecoreg_name` returns the input
  unchanged. It is useful for coarser groupings, such as a biome field,
  or for objects whose polygons were not built by
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md).
  When `NULL` (default), every polygon is dissolved into a single
  feature.

- format:

  Character. Output format. One of `"SpatVector"` (default) or `"sf"`.

## Value

A `SpatVector` or `sf` object holding the dissolved range. With `by`
supplied, the grouping field is retained along with any other field that
is constant within each group. With `by = NULL` the result carries no
attributes, since no attribute of the original polygons describes the
single merged geometry.

## See also

[`get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)()
to build the range map.

## Examples

``` r
# \donttest{
# Load available ecoregions
eco_terra <- read_ecoreg(ecoreg_name = "eco_terra", save_dir = tempdir())

# Worldwide observations of the giant panda from GBIF
obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")
#> |--------------------------------------------|
#> | Total number (all records)    :        305 |
#> | Kept records                  :         70 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE
#> Automatic choice: method = "search" (70 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Ailuropoda melanoleuca...
#> 70 records downloaded in 0.9 s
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

# Guard against an unavailable remote source
if (gbif_have(eco_terra, obs_am)) {

# Undated records are kept by get_gbif() by default; for the panda they are
# doubtful (old or misplaced), so leave them out here
obs_am <- obs_am[!is.na(obs_am$year), ]

# Range map: one polygon per occupied ecoregion
rng <- get_range(occ_coord = obs_am, ecoreg = eco_terra,
                 ecoreg_name = "ECO_NAME")
print(nrow(rng$rangeOutput))
print(sum(terra::expanse(rng$rangeOutput, unit = "km")))

# Dissolve into a single polygon. The area is unchanged, which shows the
# ecoregion polygons did not overlap.
merged <- merge_range(rng)
print(nrow(merged))
print(sum(terra::expanse(merged, unit = "km")))

}
#> ## Start of computation for species: Ailuropoda melanoleuca ###
#> 29 locations; 1 outside the ecoregions; 2 isolated (removed); extent 757 km
#> 4 occupied ecoregion(s): buffer = 3, fill = 1
#> ## End of computation for species: Ailuropoda melanoleuca ###
#> [1] 4
#> [1] 436759.5
#> [1] 1
#> [1] 436759.5
# }
```
