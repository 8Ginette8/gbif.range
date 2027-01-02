# Split Data into Approximately Balanced Folds

Create a fold-assignment vector for random or spatially structured
cross-validation.

## Usage

``` r
make_blocks(
  nfolds = 5,
  df = data.frame(),
  nblocks = nfolds * 2,
  npoints = NA,
  pres = numeric()
)
```

## Arguments

- nfolds:

  Numeric. Number of folds to create.

- df:

  Optional `data.frame`. Columns define the structure used to build
  folds. When omitted, random folds are created from `npoints`.

- nblocks:

  Numeric. Number of initial clusters used to build the folds. Must be
  at least `nfolds`.

- npoints:

  Optional numeric. Number of observations to split when `df` is not
  supplied.

- pres:

  Optional binary vector. Used to restrict CLARA clustering to a subset
  of rows and assign the remainder by nearest neighbours.

## Value

An integer vector of length `nrow(df)` or `npoints`, giving the fold
assignment for each observation.

## Details

If `df` has one column, folds are based on quantile bins. If `df` has
two or more columns, folds are based on CLARA clustering. Remaining
clusters are assigned to folds with an optimization step that tries to
balance fold sizes as evenly as possible.

## References

Brun, P., Thuiller, W., Chauvier, Y., Pellissier, L., Wüest, R. O.,
Wang, Z., & Zimmermann, N. E. (2020). Model complexity affects species
distribution projections under climate change. Journal of Biogeography,
47(1), 130-142.
[doi:10.1111/jbi.13700](https://doi.org/10.1111/jbi.13700)

## See also

[`cv_range`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)()
which uses this function internally to create cross-validation folds.

## Examples

``` r
# \donttest{
# Downloading worldwide all the observations of the great panda
obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")
#> |--------------------------------------------|
#> | Total number (all records)    :        305 |
#> | Kept records                  :         70 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE
#> Automatic choice: method = "search" (70 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Ailuropoda melanoleuca...
#> 70 records downloaded in 2.4 s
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
if (gbif_have(obs_am)) {

# Create a vector of folds (n = 5) spatially blocked (n = 5)
block_am <- make_blocks(
    nfolds = 5,
    df = obs_am[, c("decimalLatitude","decimalLongitude")],
    nblocks = 5
)

# Plot one colour per fold
countries <- terra::vect(
  system.file("extdata", "world_countries.shp", package = "gbif.range")
)
countries_focus <- terra::crop(
    countries,
    terra::ext(73.0, 135.0, 18.0, 54.0)
)
terra::plot(countries_focus, col = "#bcbddc")
graphics::points(
    obs_am[, c("decimalLongitude","decimalLatitude")],
    pch = 20,
    col = block_am,
    cex = 1
)

}

# }
```
