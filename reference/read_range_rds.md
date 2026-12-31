# Read a Range File Saved by `species_csvs_to_ranges()`

Convenience wrapper around
[`readRDS()`](https://rdrr.io/r/base/readRDS.html) for range files saved
with `range_save_as = "rds"`.

## Usage

``` r
read_range_rds(file, ecoreg = NULL, elevation = NULL)
```

## Arguments

- file:

  Path to an `.rds` range file created by
  [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md).

- ecoreg:

  Optional. The ecoregion layer used to build the range (as given to
  [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md):
  a spatial object, a built-in name such as `"eco_terra"`, or a file
  path). It is not saved in the file; when given, it is put back in
  `init.args`, so the result can go straight to
  [`cv_range`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)()
  or
  [`robustness_range`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)().
  The coast-clipped polygons of `read_ecoreg("eco_hd_marine")` are kept.

- elevation:

  Optional `SpatRaster`: the DEM given to `get_range(elevation = )`. A
  DEM is not saved in the file (`elevation = TRUE` is); when given, it
  is put back in `init.args`. Ignored, with a warning, when the range
  was not built with your own elevation raster.

## Value

An object of class `getRange`, with fields `init.args`, `rangeOutput`
and `diagnostics`, as returned by
[`get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)().
A layer that was not saved and not given (`ecoreg`, or a DEM in
`elevation`) is `NULL` in `init.args`, and a note says to give it with
the arguments above before calling
[`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
or
[`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md).
`diagnostics` is `NULL` for files written before 2.0.0.

## See also

[`species_csvs_to_ranges`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md)()
which creates the files read by this function.

## Examples

``` r
# \donttest{
if (requireNamespace("data.table", quietly = TRUE)) {
  gbif_file <- system.file("extdata", "occ_example_2sps.csv", package = "gbif.range")
  split_dir <- file.path(tempdir(), "gbif_read_range_split")
  range_dir <- file.path(tempdir(), "gbif_read_range_out")

  unlink(split_dir, recursive = TRUE)
  unlink(range_dir, recursive = TRUE)

  split_gbif_by_species(
    input_file = gbif_file,
    outdir = split_dir,
    chunk_size = 10,
    sep_in = "\t",
    sep_out = "\t",
    overwrite = TRUE,
    verbose = FALSE
  )

  occ_example <- utils::read.delim(gbif_file, sep = "\t", stringsAsFactors = FALSE)
  eco_terra <- read_ecoreg(
    "eco_terra",
    save_dir = tempdir()
  )

  # read_ecoreg() returns NULL if the remote source is unavailable
  if (gbif_have(eco_terra)) {

  eco_crop <- terra::crop(
    eco_terra,
    terra::ext(
      min(occ_example$decimalLongitude) - 5,
      max(occ_example$decimalLongitude) + 5,
      min(occ_example$decimalLatitude) - 5,
      max(occ_example$decimalLatitude) + 5
    )
  )

  range_summary <- species_csvs_to_ranges(
    species_dir = split_dir,
    ecoreg = eco_crop,
    ecoreg_name = "ECO_NAME",
    outdir = range_dir,
    range_save_as = "rds",
    sep_in = "\t",
    overwrite = TRUE,
    format = "SpatVector",
    verbose = FALSE
  )

  # Give the ecoregion layer back (it is not saved in the file), so the
  # range can go straight to cv_range() or robustness_range()
  rg <- read_range_rds(range_summary$range_file[1], ecoreg = eco_crop)
  print(class(rg))
  print(nrow(rg$rangeOutput))
  print(rg$diagnostics$ecoregions)
  terra::plot(rg$rangeOutput)
  cv <- cv_range(rg, seed = 1, verbose = FALSE)

  }
}
#> [1] "getRange"
#> attr(,"package")
#> [1] "gbif.range"
#> [1] 7
#>                                                        ecoregion locations
#> 1        Arabian Desert And East Sahero-Arabian Xeric Shrublands         6
#> 2 Eastern Mediterranean Conifer-Sclerophyllous-Broadleaf Forests         8
#> 3                                      Ethiopian Montane Forests         1
#> 4                        Himalayan Subtropical Broadleaf Forests         1
#> 5                                      Mesopotamian Shrub Desert         2
#> 6                               Northwestern Thorn Scrub Forests         1
#> 7                              Terai-Duar Savanna And Grasslands         1
#>   buffer_km   type
#> 1       981 buffer
#> 2      3885  whole
#> 3      3885  whole
#> 4      3885  whole
#> 5      3885  whole
#> 6       981 buffer
#> 7      3885  whole

#> Fewer than 25 unique locations (20): jackknife instead of 'random-cv'.
# }
```
