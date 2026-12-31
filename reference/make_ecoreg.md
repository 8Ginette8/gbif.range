# Build Custom Ecoregions from Environmental Layers

Cluster multi-layer environmental data to create a custom ecoregion map
that can be used directly in
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md).

## Usage

``` r
make_ecoreg(
  env = NULL,
  nclass = NULL,
  path = "",
  name = "",
  format = c("SpatVector", "sf", "SpatRaster"),
  standardize = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- env:

  Raster stack. Can be any abiotic or biotic factors thought of defining
  ecoregions boundaries. Accepted classes are `SpatRaster`,
  `RasterBrick`, and `RasterStack`.

- nclass:

  Numeric. Number of environmental classes to create.

- path:

  Optional character. Directory where the output should be written.
  Leave empty to return the result directly.

- name:

  Character. Output file name without extension when `path` is used.

- format:

  Output format. One of `"SpatVector"` (default), `"sf"`, or
  `"SpatRaster"`. `"SpatRaster"` returns the raw cluster raster instead
  of converting to polygons.

- standardize:

  Logical. Should each layer be rescaled to mean 0 and standard
  deviation 1 before clustering? Default is `TRUE`, so that every layer
  weighs equally whatever its unit (e.g. degrees, millimetres, pH).

- verbose:

  Logical. Should progress messages be printed? Default is `TRUE`.

- ...:

  Additional arguments passed to
  [`cluster::clara()`](https://rdrr.io/pkg/cluster/man/clara.html).

## Value

If `path == ""`, returns the generated raster or polygon object.
Otherwise, writes the output to disk as a GeoTIFF or Shapefile.

## Details

This function is useful when the packaged ecoregion layers are too
coarse for a study area or when a custom environmental regionalization
is needed. Clusters are created with the CLARA algorithm on the
multivariate environmental space represented by `env`. By default,
layers are standardized first; without it, layers with large values
(e.g. precipitation in mm) dominate the clustering.

When `env` is projected (not longitude / latitude), the polygons
(`"SpatVector"` and `"sf"`) are converted to longitude / latitude
(WGS84, EPSG:4326) so that
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
can use them; the `"SpatRaster"` output keeps the projection of `env`,
with one layer named `"EcoRegion"`.

## References

Chauvier, Y., Zimmermann, N. E., Poggiato, G., Bystrova, D., Brun, P., &
Thuiller, W. (2021). Novel methods to correct for observer and sampling
bias in presence-only species distribution models. Global Ecology and
Biogeography, 30(11), 2312-2325.
[doi:10.1111/geb.13383](https://doi.org/10.1111/geb.13383)

Maechler, M., Rousseeuw, P., Struyf, A., Hubert, M., & Hornik, K.
(2021). cluster: Cluster Analysis Basics and Extensions. R package
version 2.1.2. <https://CRAN.R-project.org/package=cluster/>

Reynolds, A. P., Richards, G., de la Iglesia, B., & Rayward-Smith, V. J.
(2006). Clustering rules: A comparison of partitioning and hierarchical
clustering algorithms. Journal of Mathematical Modelling and Algorithms,
5(4), 475-504.
[doi:10.1007/s10852-005-9022-1](https://doi.org/10.1007/s10852-005-9022-1)

Schubert, E., & Rousseeuw, P. J. (2019). Faster k-Medoids clustering:
Improving the PAM, CLARA, and CLARANS algorithms. In G. Amato, C.
Gennaro, V. Oria, & M. Radovanović (Eds.), Similarity search and
applications. SISAP 2019. Lecture Notes in Computer Science (Vol. 11807,
pp. 171-187). Springer.

## See also

[`get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)()
to build a range map using the ecoregion layer produced here.

## Examples

``` r
# Open data
rst_path <- paste0(
  system.file(package = "gbif.range"),
  "/extdata/rst_enl.tif"
)
rst <- terra::rast(rst_path)
shp_path <- paste0(
  system.file(package = "gbif.range"),
  "/extdata/shp_lonlat.shp"
)
shp_lonlat <- terra::vect(shp_path)
rst <- terra::crop(rst, shp_lonlat)

# Apply the function by inferring 50 environmental classes
my_eco <- make_ecoreg(env = rst,
  nclass = 50,
  format = "sf"
)
#> CLARA algorithm processing...
#> Generating polygons...

# \donttest{
# Downloading in the European Alps the observations of one plant species
obs_paed <- get_gbif(
  sp_name = "Paederota bonarota",
  geo = shp_lonlat,
  grain = 1
)
#> |--------------------------------------------|
#> | Total number (all records)    :       1292 |
#> | Kept records                  :        801 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE by default ('geo' was set)
#> Automatic choice: method = "search" (801 records; the limit is 80,000 for a grain below 10 km)
#> Downloading the GBIF records of Paederota bonarota...
#> 801 records downloaded in 5.4 s
#> Filtering of the records with coordinates:
#> ----------------------------------------------
#>                     step removed remaining
#>          Grain filtering     156       645
#>       Duplicated records      45       600
#>          Absence records       0       600
#>          Basis selection      78       522
#>  Establishment selection       0       522
#>               Time frame       0       522
#>        Identical records       0       522
#>         Raster centroids       0       522
#> Initial records         : 801
#> Total removed           : 279
#> Final records (XY)      : 522
#> ----------------------------------------------
#> Final records (no XY)   : 0

# Guard against an unavailable remote source
if (gbif_have(obs_paed)) {

# Create the range map based on the custom ecoregions at 5 x 5 km
# resolution (distances adapt to the species extent)
range_paed <- get_range(
  occ_coord = obs_paed,
  ecoreg = my_eco,
  ecoreg_name = "EcoRegion",
  res = 0.05
)

# Plot
countries <- terra::vect(
  system.file("extdata", "world_countries.shp", package = "gbif.range")
)
terra::plot(terra::crop(countries,terra::ext(rst)), col = "#bcbddc")
terra::plot(
  merge_range(range_paed),
  add = TRUE,
  col = "darkgreen",
  axes = FALSE,
  legend = FALSE
)
graphics::points(
  obs_paed[, c("decimalLongitude","decimalLatitude")],
  pch = 20,
  col = "#99340470",
  cex = 1
)

}
#> ## Start of computation for species: Paederota bonarota ###
#> 509 locations; 0 outside the ecoregions; 4 isolated (removed); extent 207 km
#> 32 occupied ecoregion(s): buffer = 27, fill = 5
#> ## End of computation for species: Paederota bonarota ###

# }
```
