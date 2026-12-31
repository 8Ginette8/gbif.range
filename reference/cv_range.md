# Evaluate a Range Map by Cross-Validation

Rebuild a
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
model repeatedly from subsets of the occurrence data stored in a
`getRange` object and evaluate each rebuild against held-out
observations.

## Usage

``` r
cv_range(
  range_object = NULL,
  cv = "random-cv",
  nfolds = 5,
  nblocks = 6,
  backpoints = 10000,
  seed = NULL,
  verbose = TRUE
)
```

## Arguments

- range_object:

  `getRange` object. Typically returned by
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md).

- cv:

  Character. String specifying the cross-validation strategy:
  `"random-cv"`, `"block-cv"` or `"jackknife"`. With fewer than 25
  unique locations, `"jackknife"` is always used (with a message).

- nfolds:

  Numeric. Number of folds: a whole number of 2 or more (not used by the
  jackknife).

- nblocks:

  Numeric. Multiplier used when `cv = "block-cv"` to define the total
  number of spatial blocks as `nfolds * nblocks`. Default `6` (30 blocks
  with 5 folds; see Details). Each block needs at least 4 unique
  locations: with fewer than `4 * nfolds * nblocks` locations, fewer
  blocks are used (`floor(locations / 4)`, at least `nfolds`), with a
  message; below `4 * nfolds` locations, `"block-cv"` stops.

- backpoints:

  Numeric. Number of regularly spaced background points used as
  pseudo-absences. Default is `10000`.

- seed:

  Optional integer. Seed for the fold assignment, so that a
  cross-validation can be repeated exactly. The global random state is
  restored afterwards. Default `NULL` (no seed).

- verbose:

  Logical. Should progress messages be printed? In an interactive
  session, a line `running \ 45%` shows the share of folds (or jackknife
  locations) done; it is erased when done and never shown in scripts or
  reports.

## Value

A data frame with one row per fold plus a `Mean` row, and the columns
`TP`, `FA`, `TA`, `FP`, `Precision`, `Sensitivity`, `Specificity`, and
`TSS`. For the jackknife, one row per left-out location (`JK1`, `JK2`,
...): `TP` = 1 when it falls inside the rebuilt range, `FA` = 1
otherwise, and only `Sensitivity` is computed (the other columns are
`NA`); the `Mean` row gives the jackknife sensitivity. The strategy used
is stored in `attr(x, "cv")`.

## Details

The function rebuilds the range map `nfolds` times. In each iteration,
one fold is reserved for evaluation and the remaining folds are used for
training.

Three strategies are available: random cross-validation, spatial block
cross-validation and the jackknife (below). Block cross-validation
reduces the influence of spatial autocorrelation by grouping nearby
observations before splitting them across folds. Random folds are
samples of the same data, with the same spatial pattern and biases, so a
high score shows that the map fits its own records, not that the range
is correct.

With spatial blocks, the verdict depends mainly on the number of blocks.
Few large blocks hold out whole populations, so they test whether the
map reaches populations with no records; this penalises
`strategy = "strict"` by design, since it does not extend there. Many
small blocks approach random cross-validation. In tests on three
Australian species, held-out sensitivity of strict maps rose from
0.32-0.62 with 10 blocks to 0.60-0.74 with 30 and 0.81-0.87 with 50
(random: 0.86-0.91). There is no right number without an independent
reference, so use block and random cross-validation as rough checks
only:
[`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
(25 records or more) and the jackknife (fewer) are the main checks.

Because true absences are generally unavailable, the evaluation uses a
regular grid of background points as pseudo-absences and reports
precision, sensitivity, specificity, and TSS.

**Jackknife** (`cv = "jackknife"`, and always with fewer than 25 unique
locations): each unique location (coordinates rounded to 4 decimals) is
left out in turn, the range is rebuilt from the others, and the left-out
location is checked against the rebuilt polygons. The result is the
jackknife sensitivity, the share of left-out locations inside the range
built without them. Background points are not used. With few records,
random and block folds are too small to judge a map; in tests on IUCN
species, the jackknife sensitivity tracked agreement with independent
maps best below 25 records (and
[`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
above).

Refits use the arguments stored in `range_object` (strategy, buffer,
elevation filter, ...). Records outside the extent of the range map are
removed first.

## References

Roberts, D. R., Bahn, V., Ciuti, S., Boyce, M. S., Elith, J., Guillera-
Arroita, G., ... & Dormann, C. F. (2017). Cross-validation strategies
for data with temporal, spatial, hierarchical, or phylogenetic
structure. Ecography, 40(8), 913-929.
[doi:10.1111/ecog.02881](https://doi.org/10.1111/ecog.02881)

Chauvier, Y., Zimmermann, N. E., Poggiato, G., Bystrova, D., Brun, P., &
Thuiller, W. (2021). Novel methods to correct for observer and sampling
bias in presence-only species distribution models. Global Ecology and
Biogeography, 30(11), 2312-2325.
[doi:10.1111/geb.13383](https://doi.org/10.1111/geb.13383)

## See also

[`get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)()
to build the range map being evaluated,
[`robustness_range`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)()
for the stability of the map under resampling, and
[`make_blocks`](https://8ginette8.github.io/gbif.range/reference/make_blocks.md)()
for the underlying fold-assignment logic.

## Examples

``` r
# \donttest{
# Load available ecoregions
eco_terra <- read_ecoreg(
    ecoreg_name = "eco_terra",
    save_dir = tempdir(),
    format = "sf"
)

# First download the worldwide observations of the panda from GBIF
obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")
#> |--------------------------------------------|
#> | Total number (all records)    :        305 |
#> | Kept records                  :         70 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE
#> Automatic choice: method = "search" (70 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Ailuropoda melanoleuca...
#> 70 records downloaded in 1.6 s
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

# Both calls above depend on remote services and return NULL or an empty
# table if those are unavailable, so guard the rest of the example
if (gbif_have(eco_terra, obs_am)) {

# Undated records are kept by get_gbif() by default; for the panda they are
# doubtful (old or misplaced), so leave them out here
obs_am <- obs_am[!is.na(obs_am$year), ]

# Build a range map from occurrence points
range_panda <- get_range(
    occ_coord = obs_am,
    ecoreg = eco_terra,
    ecoreg_name = "ECO_NAME",
    format = "sf"
)
# Cross-validation with 5 folds (the jackknife is used instead below 25
# unique locations)
am_test <- cv_range(range_object = range_panda)
print(am_test)

# Stability of the map under resampling (main check from 25 records on)
am_rob <- robustness_range(range_panda, seed = 1)
print(am_rob$index)

}
#> ## Start of computation for species: Ailuropoda melanoleuca ###
#> 29 locations; 1 outside the ecoregions; 2 isolated (removed); extent 757 km
#> 4 occupied ecoregion(s): buffer = 3, fill = 1
#> ## End of computation for species: Ailuropoda melanoleuca ###
#>      TP  FA     TA    FP   Precision Sensitivity Specificity       TSS
#> CV1   6 0.0 1184.0 815.0 0.007308161   1.0000000   0.5922961 0.5922961
#> CV2   5 1.0 1473.0 526.0 0.009416196   0.8333333   0.7368684 0.5702018
#> CV3   5 0.0 1191.0 809.0 0.006142506   1.0000000   0.5955000 0.5955000
#> CV4   3 0.0 1270.0 732.0 0.004081633   1.0000000   0.6343656 0.6343656
#> CV5   6 0.0 1230.0 770.0 0.007731959   1.0000000   0.6150000 0.6150000
#> Mean  5 0.2 1269.6 730.4 0.006936091   0.9666667   0.6348060 0.6014727
#> Robustness index: 0.39 (5 maps, random-cv, 29 unique locations)
#> [1] 0.3904609
# }
```
