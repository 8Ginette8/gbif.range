# Read Global Environmental Layers

Load ready-made global environmental layers, for example to build custom
ecoregions with
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md).
Layers are downloaded from the gbif.range GitHub release (3 to 11 MB
each; elevation ~210 MB) into `save_dir`; later calls read them from
disk. With the default
[`tempdir()`](https://rdrr.io/r/base/tempfile.html), files are kept for
the current R session only: set `save_dir` (or
`options(gbif.range.save_dir = )`) to keep them.

## Usage

``` r
read_env(layers = "climate", extent = NULL, real_units = TRUE, save_dir = NULL)
```

## Arguments

- layers:

  Character. Layer names from `names(env_list)` (`"bio1"`, `"bio12"`,
  `"bio4"`, `"bio15"`, `"ph"`, `"sand"`, `"fapar"`, `"hfp"`,
  `"elevation"`) and/or group names (`"climate"`, `"soil"`,
  `"vegetation"`, `"human"`, `"elevation"`). Default is `"climate"`
  (bio1, bio12, bio4, bio15). `"elevation"` lies on a different grid and
  must be requested alone.

- extent:

  Optional. Area to keep: a `SpatExtent`, a numeric vector
  `c(xmin, xmax, ymin, ymax)` in degrees, or any object with an extent
  (`SpatVector`, `SpatRaster`, `sf`,
  [`sf::st_bbox()`](https://r-spatial.github.io/sf/reference/st_bbox.html));
  objects in another projection are converted to longitude / latitude
  first. Checked before any download. Default `NULL` keeps the whole
  world.

- real_units:

  Logical. Layers are stored as integers to keep files small. If `TRUE`
  (default), values are converted to the units listed in `env_list`
  (e.g. degrees C instead of degrees C x 10). This has no effect on
  [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md),
  which standardizes layers by default.

- save_dir:

  Character. Directory where downloaded files are stored. Defaults to
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html) unless the
  `gbif.range.save_dir` option or `GBIF_RANGE_SAVE_DIR` environment
  variable is set.

## Value

A `SpatRaster` with one layer per requested variable, or `NULL` (with a
message) if a layer could not be downloaded.

## Details

Climate, soil, vegetation and human footprint layers share one global
grid of 2.5 arc-minutes (~5 km), land only. Soil, vegetation and human
footprint have no values on ice sheets, large lakes and Antarctica, so
cells there are dropped by
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
when these layers are used.

The human footprint describes current human pressure: include it only to
delineate ecoregions of today's landscape, not natural ranges.

The elevation layer is ETOPO 2022 at its native 1 arc-minute (~2 km),
with land elevation and ocean depth, for the elevation-band filter.

Please cite the original sources (see `env_list` and the references).

## References

Karger, D. N., Conrad, O., Boehner, J., Kawohl, T., Kreft, H.,
Soria-Auza, R. W., Zimmermann, N. E., Linder, H. P., & Kessler, M.
(2017). Climatologies at high resolution for the earth's land surface
areas. Scientific Data, 4, 170122.
[doi:10.1038/sdata.2017.122](https://doi.org/10.1038/sdata.2017.122)

Poggio, L., de Sousa, L. M., Batjes, N. H., Heuvelink, G. B. M., Kempen,
B., Ribeiro, E., & Rossiter, D. (2021). SoilGrids 2.0: producing soil
information for the globe with quantified spatial uncertainty. SOIL, 7,
217-240.
[doi:10.5194/soil-7-217-2021](https://doi.org/10.5194/soil-7-217-2021)

Hacklaender, J., Parente, L., Ho, Y.-F., Hengl, T., Simoes, R., Consoli,
D., Sahin, M., Tian, X., Jung, M., Herold, M., Duveiller, G., Weynants,
M., & Wheeler, I. (2024). Land potential assessment and trend-analysis
using 2000-2021 FAPAR monthly time-series at 250 m spatial resolution.
PeerJ, 12, e16972.
[doi:10.7717/peerj.16972](https://doi.org/10.7717/peerj.16972)

Mu, H., Li, X., Wen, Y., Huang, J., Du, P., Su, W., Miao, S., & Geng, M.
(2022). A global record of annual terrestrial Human Footprint dataset
from 2000 to 2018. Scientific Data, 9, 176.
[doi:10.1038/s41597-022-01284-8](https://doi.org/10.1038/s41597-022-01284-8)

NOAA National Centers for Environmental Information (2022). ETOPO 2022
15 Arc-Second Global Relief Model.
[doi:10.25921/fd45-gt74](https://doi.org/10.25921/fd45-gt74)

## See also

[`env_list`](https://8ginette8.github.io/gbif.range/reference/env_list.md)
for the available layers, and
[`make_ecoreg`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)()
to build custom ecoregions from them.

## Examples

``` r
# \donttest{
# Climate layers for Australia, then 60 custom ecoregions
env <- read_env("climate", extent = c(112, 155, -45, -9), save_dir = tempdir())
#> Files downloaded to tempdir() are kept for this R session only; set 'save_dir' (or options(gbif.range.save_dir = <folder>)) to keep them.
#> Downloading bio1 (Mean annual temperature, 3 to 11 MB) to /tmp/RtmpoFc0BP
#> Downloading bio12 (Annual precipitation, 3 to 11 MB) to /tmp/RtmpoFc0BP
#> Downloading bio4 (Temperature seasonality (SD of monthly means), 3 to 11 MB) to /tmp/RtmpoFc0BP
#> Downloading bio15 (Precipitation seasonality (coefficient of variation), 3 to 11 MB) to /tmp/RtmpoFc0BP
if (!is.null(env)) {
  eco <- make_ecoreg(env, nclass = 60)
}
#> CLARA algorithm processing...
#> Generating polygons...
# }
```
