# Create Species Range Maps from Occurrences and Ecoregions

Estimate ecologically informed species ranges from occurrence data and
an ecoregion layer: records are grouped, isolated records are set aside,
and each occupied ecoregion receives the part of the range its records
support, clipped to the ecoregion.

## Usage

``` r
get_range(
  occ_coord = NULL,
  ecoreg = NULL,
  ecoreg_name = NULL,
  strategy = c("balanced", "strict", "inclusive"),
  elevation = NULL,
  buffer = NULL,
  outliers = FALSE,
  format = c("SpatVector", "sf", "SpatRaster"),
  res = 0.1,
  verbose = TRUE,
  ...
)
```

## Arguments

- occ_coord:

  `getGBIF` object returned by
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  or a `data.frame` containing the columns `decimalLongitude` and
  `decimalLatitude` (numbers). Records with missing, infinite or
  out-of-range coordinates (beyond +/-180 / +/-90) are removed and
  counted in a message.

- ecoreg:

  Spatial ecoregion layer in WGS84. Accepted classes are
  `SpatialPolygonsDataFrame`, `SpatVector`, and `sf`. This can be a
  downloaded layer from
  [`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
  or a custom layer created by
  [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md).
  A layer in another coordinate system is projected to longitude /
  latitude; a layer without one is taken as longitude / latitude when
  its coordinates fit, otherwise an error is given. The layer is used as
  given; only the invalid geometries of the ecoregions holding records
  are repaired
  ([`terra::makeValid()`](https://rspatial.github.io/terra/reference/is.valid.html)),
  and ecoregions are merged by name. A polygon without a name in
  `ecoreg_name` (`NA` or `""`) keeps its records and is its own
  ecoregion, never merged with another, named `"unnamed_<row>"` (its row
  in `ecoreg`). A message gives the number of locations concerned. Tip:
  in `eco_hd_marine`, `"ECOREGION"` has no name in the open ocean,
  `"PROVINC"` has names everywhere.

- ecoreg_name:

  Character. String naming the field in `ecoreg` that defines ecoregion
  categories. For `eco_terra`, for example, `"ECO_NAME"` is the most
  detailed level. When `ecoreg` comes from
  [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md),
  `"EcoRegion"` is used automatically.

- strategy:

  Character. How far the range may extend beyond the records:
  `"balanced"` (default), `"strict"` or `"inclusive"`. The three
  strategies set one factor \\c\\ = 1.0 (strict), 1.6 (balanced) or 2.2
  (inclusive) that scales every distance of the method (see Details).

- elevation:

  Optional elevation / depth filter. `NULL` (default): no filter
  (`FALSE` is the same). `TRUE`: ETOPO 2022 land elevation and ocean
  depth at ~2 km, downloaded with `read_env("elevation")` (~210 MB; see
  [`?read_env`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
  for where it is kept). Or a `SpatRaster` in longitude / latitude with
  elevations in m (first layer used). The range is clipped to the
  elevation band of its records (see Details). The raster should cover
  the whole range: parts of the range outside it are removed. The value
  is stored in `init.args`, so
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  and
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
  refits use the same filter.

- buffer:

  Manual override (see Details). Default `NULL`.

- outliers:

  Logical. Should isolated records (outliers) be kept? Default is
  `FALSE`: they are removed by the isolation rule (see Details).

- format:

  Character. Output format for the range map. One of `"SpatVector"`
  (default), `"sf"`, or `"SpatRaster"`. `"SpatRaster"` rasterizes the
  range at the resolution set by `res`.

- res:

  Numeric. Output resolution in degrees when `format = "SpatRaster"`.
  Default is `0.1` (about 11.1 km at the equator). The achievable
  resolution is constrained by the spatial precision of `ecoreg`. Must
  be above 0 and at most 1. The grid has a whole number of cells per
  degree (`1 / res` rounded), so e.g. `res = 0.3` gives 0.333.

- verbose:

  Logical. Should progress messages be printed? In an interactive
  session, a line `running \ 45%` shows the share of occupied ecoregions
  built; it is erased when done and never shown in scripts or reports.

- ...:

  Not used. Arguments of gbif.range \< 2.0.0 (`method`,
  `degrees_outlier`, `clust_pts_outlier`, `buff_width_point`,
  `buff_incrmt_pts_line`, `buff_width_polygon`, `dir_temp`) stop with a
  message (see "Reproducing older results").

## Value

An object of class `getRange` with the fields `init.args`, containing
the arguments and data used to build the map, `rangeOutput`, containing
the resulting `SpatVector`, `sf`, or `SpatRaster` object, and
`diagnostics`: a short summary of what was done, a list with `strategy`,
`extent_km` (\\L\\), the number of unique `locations`, the number of
locations set aside (`outside` the ecoregions) and removed as
`isolated`, and `ecoregions`, a table with, per occupied ecoregion, the
`locations`, the distance used (`buffer_km`) and the `type`: `"buffer"`
(buffered record groups, step 4), `"fill"` (filled from the records,
step 4) or `"whole"` (the whole ecoregion, step 5). Two more entries
appear only when used: `coast_cut_km2` (area removed by the cut to the
sea with `eco_hd_marine`) and `elevation` (the `band` in m, the number
of `locations` it was computed from, the range area after filtering and
the area removed (km2), and whether the filter was `applied`). The
manual overrides `buffer` and `outliers` are in `init.args`.

For `format = "SpatVector"` and `format = "sf"`, the range is returned
as **one feature per occupied ecoregion** rather than a single merged
polygon. Features may be multipart where a species occupies several
disjoint patches of the same ecoregion;
[`terra::disagg()`](https://rspatial.github.io/terra/reference/disaggregate.html)
separates them. Because ecoregions do not overlap, the features do not
overlap either, so their areas are additive and `sum(terra::expanse(x))`
gives the total range size. Each feature carries the `ecoreg_name` field
it was clipped to plus a `species` column. Use
[`merge_range()`](https://8ginette8.github.io/gbif.range/reference/merge_range.md)
to dissolve the features into one polygon, or `format = "SpatRaster"`
for a gridded range.

## Details

**Method.** All distances are great-circle distances in km. Records are
reduced to unique locations (coordinates rounded to 4 decimals). \\L\\
is the species extent (twice the 90th percentile of the distances to the
records' centre); records are counted in cells of \\L / 50\\ (at least 1
km).

1.  Records outside every ecoregion are set aside.

2.  Isolation: locations linked by steps of at most 5% of \\L\\ form a
    group. A group of at most 3 locations whose nearest other record is
    farther than \\0.16 c L\\ is removed. In addition, locations linked
    by steps of at most \\0.16 c L\\ form clusters; a cluster (other
    than the one with most locations) whose nearest other record is
    farther than \\0.5 L\\, holding fewer than 1% of the locations and
    covering fewer than 10 occupied cells, is removed: records far from
    the range and too few to form a population of their own (e.g. zoo or
    misplaced records), even when several such groups lie near each
    other. Both kinds are removed farthest first, only from 10 occupied
    cells on, and at most 10% of the cells.

3.  Distance, per occupied ecoregion: the expected number of cells \\E\\
    is the species' cell density times the ecoregion area. With at least
    \\E\\ occupied cells, the records' spacing is \\s = \sqrt{area /
    cells}\\; with fewer ("thin evidence"), \\s = \sqrt{area / E}\\. The
    buffer distance is \\r = \max(c s, 0.07 c L)\\.

4.  Fill: an ecoregion with enough evidence and at most \\\pi c^2\\
    occupied cells is filled from its records up to \\\max((c - 1) L,
    r)\\ (strict: \\r\\). Otherwise each group of records becomes a
    convex hull (a line or a point for fewer than 3 locations) buffered
    by \\r\\.

5.  The buffers are clipped to the ecoregion. When the distance is at
    least the ecoregion's span, or 10,000 km, the whole ecoregion is
    taken.

A short summary of what was done is returned in `diagnostics` (see
Value).

**Manual overrides.** `buffer`: a distance in km used as the buffer
distance in every ecoregion instead of step 3, with no fill (step 4);
`NULL` (default) keeps the adaptive distance. `outliers = TRUE` keeps
isolated records (skips the isolation rule, step 2); records outside the
ecoregions are still set aside. For species whose GBIF records come
mostly from an introduced range, restrict the records to the native
range first, or use `outliers = TRUE`. Both overrides are stored in
`init.args`, so refits use them.

**Elevation filter** (`elevation`, off by default). The band is the 0.5%
to 99.5% quantiles of the elevation of the record locations, widened by
100 m on both sides; with fewer than 20 locations, the minimum and
maximum are used instead; with fewer than 3 locations with an elevation,
nothing is done. The range is then clipped to the DEM cells within the
band, at the DEM's own resolution. The band uses the unique locations
kept for the range: inside the ecoregions and not removed as isolated
(all of them with `outliers = TRUE`). On ETOPO 2022, ocean cells carry
depths (negative values), so the filter acts as a depth filter for
marine species.

**Ecoregion layers.** Download-ready layers
([`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)):
`eco_terra` for terrestrial species, `eco_fresh` for freshwater species,
and `eco_hd_marine` (recommended) or `eco_marine` for marine species.
`eco_hd_marine` covers coastal ecoregions and the open ocean (pelagic
provinces). The range is built on its polygons that are not clipped to
the coast, so records on the shore are kept, and the final range is then
cut with the coast-clipped polygons of the same dataset, so it holds no
land; `read_ecoreg("eco_hd_marine")` provides both and `get_range()`
does this automatically (with a warning when a layer with the
`eco_hd_marine` fields comes without the coast-clipped polygons, e.g.
after conversion to `sf`). `eco_marine` (coastal ecoregions only, no
open ocean) remains available; its polygons extend over land and the
range is not cut to the sea.

**Reproducing older results.** The method of gbif.range \< 2.0.0
(k-nearest-neighbour outliers in degrees, Gaussian-mixture / k-means
clusters, fixed buffers in degrees) was removed in 2.0.0. To reproduce
results of earlier versions, install gbif.range 1.9.2:
`remotes::install_version("gbif.range", "1.9.2")`.

## References

Hagen, O., Vaterlaus, L., Albouy, C., Brown, A., Leugger, F., Onstein,
R. E., Novaes de Santana, C., Scotese, C. R., & Pellissier, L. (2019).
Mountain building, climate cooling and the richness of cold-adapted
plants in the Northern Hemisphere. Journal of Biogeography.
[doi:10.1111/jbi.13653](https://doi.org/10.1111/jbi.13653)

Lyu, L., Leugger, F., Hagen, O., Fopp, F., Boschman, L. M., Strijk, J.
S., ... & Pellissier, L. (2022). An integrated high resolution mapping
shows congruent biodiversity patterns of Fagales and Pinales. New
Phytologist, 235(2), 759-772.
[doi:10.1111/nph.18158](https://doi.org/10.1111/nph.18158)

Olson, D. M., Dinerstein, E., Wikramanayake, E. D., Burgess, N. D.,
Powell, G. V. N., Underwood, E. C., D'Amico, J. A., Itoua, I., Strand,
H. E., Morrison, J. C., Loucks, C. J., Allnutt, T. F., Ricketts, T. H.,
Kura, Y., Lamoreux, J. F., Wettengel, W. W., Hedao, P., Kassem, K. R.
(2001). Terrestrial ecoregions of the world: a new map of life on Earth.
BioScience, 51(11), 933-938.
[doi:10.1641/0006-3568(2001)051\[0933:TEOTWA\]2.0.CO;2](https://doi.org/10.1641/0006-3568%282001%29051%5B0933%3ATEOTWA%5D2.0.CO%3B2)

The Nature Conservancy (2009). Global Ecoregions, Major Habitat Types,
Biogeographical Realms and The Nature Conservancy Terrestrial Assessment
Units. GIS layers developed by The Nature Conservancy with multiple
partners, combined from Olson et al. (2001), Bailey 1995 and Wiken 1986.
Cambridge (UK): The Nature Conservancy.

Spalding, M. D., Fox, H. E., Allen, G. R., Davidson, N., Ferdaña, Z. A.,
Finlayson, M., Halpern, B. S., Jorge, M. A., Lombana, A., Lourie, S. A.,
Martin, K. D., McManus, E., Molnar, J., Recchia, C. A., Robertson, J.
(2007). Marine Ecoregions of the World: A Bioregionalization of Coastal
and Shelf Areas. BioScience, 57(7), 573-583.
[doi:10.1641/B570707](https://doi.org/10.1641/B570707)

Spalding, M. D., Agostini, V. N., Rice, J., & Grant, S. M. (2012).
Pelagic provinces of the world: a biogeographic classification of the
world's surface pelagic waters. Ocean & Coastal Management, 60, 19-30.
[doi:10.1016/j.ocecoaman.2011.12.016](https://doi.org/10.1016/j.ocecoaman.2011.12.016)

The Nature Conservancy (2012). Marine Ecoregions and Pelagic Provinces
of the World. GIS layers developed by The Nature Conservancy with
multiple partners, combined from Spalding et al. (2007) and Spalding et
al. (2012). Cambridge (UK): The Nature Conservancy.

Abell, R., Thieme, M. L., Revenga, C., Bryer, M., Kottelat, M.,
Bogutskaya, N., Coad, B., Mandrak, N., Contreras Balderas, S., Bussing,
W., Stiassny, M. L. J., Skelton, P., Allen, G. R., Unmack, P., Naseka,
A., Ng, R., Sindorf, N., Robertson, J., Armijo, E., Higgins, J. V.,
Heibel, T. J., Wikramanayake, E., Olson, D., Lopez, H. L., Reis, R. E.,
Lundberg, J. G., Sabaj Perez, M. H., Petry, P. (2008). Freshwater
Ecoregions of the World: A New Map of Biogeographic Units for Freshwater
Biodiversity Conservation. BioScience, 58(5), 403-414.
[doi:10.1641/B580507](https://doi.org/10.1641/B580507)

Hijmans, R. J. (2022). terra: Spatial Data Analysis. R package version
1.6-7. <https://CRAN.R-project.org/package=terra>

## See also

[`read_ecoreg`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)()
and
[`make_ecoreg`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)()
to prepare the ecoregion layer used here;
[`cv_range`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)(),
[`robustness_range`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)()
and
[`evaluate_range`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md)()
to evaluate the resulting range map;
[`merge_range`](https://8ginette8.github.io/gbif.range/reference/merge_range.md)()
to dissolve the returned polygons into a single range polygon.

## Examples

``` r
# \donttest{
# Load available ecoregions
eco_terra <- read_ecoreg(
    ecoreg_name = "eco_terra",
    save_dir = tempdir()
)

# First download the whole available observations of the panda from GBIF
obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")
#> |--------------------------------------------|
#> | Total number (all records)    :        305 |
#> | Kept records                  :         70 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE
#> Automatic choice: method = "search" (70 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Ailuropoda melanoleuca...
#> 70 records downloaded in 1.1 s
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

# Build a range map from occurrence points
range_panda <- get_range(
    occ_coord = obs_am,
    ecoreg = eco_terra,
    ecoreg_name = "ECO_NAME",
    format = "SpatRaster"
)

# Plot
    # Plot political world boundaries
countries <- terra::vect(
  system.file("extdata", "world_countries.shp", package = "gbif.range")
)
terra::plot(
    terra::crop(countries, terra::ext(73.0, 135.0, 18.0, 54.0)),
    col = "#bcbddc"
)

    # Plot range
terra::plot(
    range_panda$rangeOutput,
    axes = FALSE,
    box = FALSE,
    legend = FALSE,
    col = "chartreuse4",
    main = paste("Range:", obs_am$scientificName[1]),
    add = TRUE
)

    # Plot the occurrence points
graphics::points(
    obs_am[, c("decimalLongitude","decimalLatitude")],
    pch = 20,
    col = "#99340470",
    cex = 1.5
)

}
#> ## Start of computation for species: Ailuropoda melanoleuca ###
#> 29 locations; 1 outside the ecoregions; 2 isolated (removed); extent 757 km
#> 4 occupied ecoregion(s): buffer = 3, fill = 1
#> ## End of computation for species: Ailuropoda melanoleuca ###

# }
```
