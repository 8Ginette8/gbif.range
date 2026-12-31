# Metadata for Downloadable Environmental Layers

A named list describing the global environmental layers that can be
loaded with
[`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md).
Eight layers share one ~5 km grid (2.5 arc-minutes, land only) and are
meant for building custom ecoregions with
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md);
the elevation layer (~2 km, land and sea) is meant for the
elevation-band filter.

## Usage

``` r
env_list
```

## Format

A named list. Each element has the fields `file` (file name in the
release), `group` (`"climate"`, `"soil"`, `"vegetation"`, `"human"` or
`"elevation"`), `description`, `unit` (unit after rescaling), `scale`
(factor applied to the stored integers to obtain `unit`) and `source`.

## Value

A named list of length 9.

## See also

[`read_env`](https://8ginette8.github.io/gbif.range/reference/read_env.md)()
to download and load the layers.

## Examples

``` r
names(env_list)
#> [1] "bio1"      "bio12"     "bio4"      "bio15"     "ph"        "sand"     
#> [7] "fapar"     "hfp"       "elevation"
env_list$bio1
#> $file
#> [1] "gbifrange_bio1_5km.tif"
#> 
#> $group
#> [1] "climate"
#> 
#> $description
#> [1] "Mean annual temperature"
#> 
#> $unit
#> [1] "degrees C"
#> 
#> $scale
#> [1] 0.1
#> 
#> $source
#> [1] "CHELSA V2.1 (Karger et al. 2017), CC BY 4.0"
#> 
```
