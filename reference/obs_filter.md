# Filter GBIF Records by Grid Cell

Reduce the spatial density of a `getGBIF` object by retaining a single
record per grid cell and, optionally, removing cells with too few
records.

## Usage

``` r
obs_filter(gbifs, grid, threshold = NULL)
```

## Arguments

- gbifs:

  `getGBIF` object containing one or more species.

- grid:

  Raster. Defining the target spatial resolution and extent. Accepted
  classes are `SpatRaster`, `RasterLayer`, `RasterBrick`, and
  `RasterStack`.

- threshold:

  Optional integer. Specifying the minimum number of records a cell must
  contain to be retained.

## Value

A data frame with the columns `Species`, `x`, and `y`, representing the
filtered coordinates.

## Details

The function first collapses each species to one occurrence per grid
cell. If `threshold` is supplied, cells with fewer than that many
original records are then discarded. Records outside `grid` are dropped
(with a message giving their number). For `get_gbif(method = "grid")`
outputs (one row per ~10 km cell), the records are counted from column
`n`.

## See also

[`get_gbif`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)()
to produce the `getGBIF` object filtered by this function.

## Examples

``` r
# \donttest{
# Load data
shp_path <- paste0(
  system.file(package = "gbif.range"),
  "/extdata/shp_lonlat.shp"
)
shp_lonlat <- terra::vect(shp_path)
rst_path <- paste0(
  system.file(package = "gbif.range"),
  "/extdata/rst_enl.tif"
)
rst <- terra::rast(rst_path)

# Download observations for two plant species in the European Alps
obs_paed <- get_gbif(
  sp_name = "Paederota bonarota",
  geo = shp_lonlat
)
#> |--------------------------------------------|
#> | Total number (all records)    :       1293 |
#> | Kept records                  :        802 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE by default ('geo' was set)
#> Automatic choice: method = "search" (802 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Paederota bonarota...
#> 802 records downloaded in 3.0 s
#> Filtering of the records with coordinates:
#> ----------------------------------------------
#>                     step removed remaining
#>          Grain filtering      20       782
#>       Duplicated records      83       699
#>          Absence records       0       699
#>          Basis selection     137       562
#>  Establishment selection       0       562
#>               Time frame       0       562
#>        Identical records       0       562
#>         Raster centroids       0       562
#> Initial records         : 802
#> Total removed           : 240
#> Final records (XY)      : 562
#> ----------------------------------------------
#> Final records (no XY)   : 0
obs_saxi <- get_gbif(
  sp_name = "Saxifraga cernua",
  geo = shp_lonlat
)
#> |--------------------------------------------|
#> | Total number (all records)    :      20942 |
#> | Kept records                  :        447 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE by default ('geo' was set)
#> Automatic choice: method = "search" (447 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Saxifraga cernua...
#> 447 records downloaded in 3.5 s
#> Filtering of the records with coordinates:
#> ----------------------------------------------
#>                     step removed remaining
#>          Grain filtering       9       438
#>       Duplicated records     295       143
#>          Absence records       0       143
#>          Basis selection      75        68
#>  Establishment selection       0        68
#>               Time frame       0        68
#>        Identical records       0        68
#>         Raster centroids       0        68
#> Initial records         : 447
#> Total removed           : 379
#> Final records (XY)      : 68
#> ----------------------------------------------
#> Final records (no XY)   : 0

# Guard against an unavailable remote source
if (gbif_have(obs_paed, obs_saxi)) {

# Test plot
terra::plot(shp_lonlat)
graphics::points(
  obs_paed[, c("decimalLongitude","decimalLatitude")],
  pch = 20,
  col = "#238b4550",
  cex = 1
)
graphics::points(
  obs_saxi[, c("decimalLongitude","decimalLatitude")],
  pch = 20,
  col = "#99000d50",
  cex = 1
)

# Combine both datasets
both_sp <- rbind(obs_paed, obs_saxi)

# Run function
obs_filt <- obs_filter(gbifs = both_sp, grid = rst, threshold = 4)

# Check new points
terra::plot(shp_lonlat)
graphics::points(
  obs_filt[obs_filt$Species%in%"Paederota bonarota", c("x","y")],
  pch = 20,
  col = "#238b4550",
  cex = 1
)
graphics::points(
  obs_filt[obs_filt$Species%in%"Saxifraga cernua", c("x","y")],
  pch = 20,
  col = "#99000d50",
  cex = 1
)

}


# }
```
