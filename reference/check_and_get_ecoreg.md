# Check for a Local Ecoregion Layer and Download It if Needed

Check whether a target ecoregion directory exists and contains at least
one shapefile. If not, download the dataset with
[`get_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/get_ecoreg.md).

## Usage

``` r
check_and_get_ecoreg(ecoreg_name = "eco_terra", save_dir = NULL)
```

## Arguments

- ecoreg_name:

  Character. File name of the ecoregion dataset to check. See
  `ecoreg_list` for valid values.

- save_dir:

  Character. Directory where downloaded files should be stored. Defaults
  to [`tempdir()`](https://rdrr.io/r/base/tempfile.html) unless the
  `gbif.range.save_dir` option or `GBIF_RANGE_SAVE_DIR` environment
  variable is set, in which case that location is used instead.

## Value

`NULL`. The function downloads data only when required.

## See also

[`get_ecoreg`](https://8ginette8.github.io/gbif.range/reference/get_ecoreg.md)()
to force a download, and
[`read_ecoreg`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)()
which calls this function internally before loading the layer.

## Examples

``` r
# \donttest{
check_and_get_ecoreg("eco_terra", save_dir = tempdir())
#> eco_terra not found in /tmp/RtmpzPTdZW: downloading it
#> Downloading eco_terra (Terrestrial Ecoregions of the World)...
#> eco_terra saved in /tmp/RtmpzPTdZW/eco_terra
# }
```
