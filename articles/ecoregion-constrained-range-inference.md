# Part 2: Ecoregion-Based Range Inference

## Transparent setup

``` r

knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5,
  purl = FALSE
)

ext_file <- function(...) {
  path <- system.file("extdata", ..., package = "gbif.range")
  if (nzchar(path)) {
    return(path)
  }
  normalizePath(file.path("..", "inst", "extdata", ...), mustWork = TRUE)
}

library(gbif.range)
```

## Scope

This vignette focuses on the core ecological idea behind `gbif.range`:
species ranges are inferred from occurrences, but those occurrences are
constrained by ecoregions rather than expanded across the landscape as a
purely geometric hull.

The longer examples are the tiger (*Panthera tigris*), with the three
strategies side by side, and *Arctostaphylos alpinus* in the European
Alps, with custom ecoregions from the global layers of
[`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
and the elevation filter.

The relevant functions are:

- [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  for the actual range inference,
- [`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
  and `ecoreg_list` for packaged large-scale ecoregions,
- [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
  for custom ecoregions derived from any set of spatial raster layers,
- [`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
  for ready-made environmental layers (custom ecoregions) and the
  elevation layer,
- [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md),
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
  and
  [`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md)
  for checking the resulting maps.

## How `get_range()` works

[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
is designed for one focal species at a time. The idea goes back to Hagen
et al. (2019): occurrences are grouped, isolated records are set aside,
and each occupied ecoregion receives the part of the range its records
support, clipped to the ecoregion. In gbif.range 2.0.0 every distance is
in km and adapts to the species:

1.  records outside every ecoregion are set aside;
2.  **isolation**: a group of at most 3 locations far from all other
    records (relative to the species extent) is removed, and so is a far
    cluster too small to be a population of its own (e.g. zoo or
    misplaced records);
3.  **distance**: in each occupied ecoregion, the buffer distance comes
    from the spacing of its records, compared with how many records the
    ecoregion should hold given the species’ overall density (“thin
    evidence” narrows it);
4.  **fill**: an ecoregion with few but well-supported records is filled
    from them up to a reach that grows with the species extent;
5.  groups of records become buffered hulls, lines or points, clipped to
    the ecoregion; the whole ecoregion is taken when the distance spans
    it.

One setting, `strategy`, scales every distance: `"strict"` stays close
to the records and never fills beyond the buffer distance, `"balanced"`
(default) is the general choice, and `"inclusive"` extrapolates furthest
from few records. The exact rules are in
[`?get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
(Details), and a short summary of what was done is kept in
`range_obj$diagnostics`.

## A minimal offline example

The example below is deliberately small and fully offline. Two synthetic
rasters are used to create a custom ecoregion layer, then a short
occurrence table is passed to
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md).

``` r

set.seed(1)

# Create two simple environmental surfaces on a small study area.
r1 <- terra::rast(ncols = 20, nrows = 20, xmin = 0, xmax = 10, ymin = 0, ymax = 10)
terra::values(r1) <- rep(seq(0, 1, length.out = 20), each = 20)
r2 <- terra::rast(r1)
terra::values(r2) <- rep(seq(0, 1, length.out = 20), times = 20)
env <- c(r1, r2)

# Derive four custom ecoregions from the environmental layers.
eco <- make_ecoreg(env = env, nclass = 4)
#> CLARA algorithm processing...
#> Generating polygons...

# Define one species as an occurrence table in the format expected by get_range().
occ <- data.frame(
  input_search = "example_species",
  decimalLongitude = c(0.5, 1.2, 2.4, 3.6, 2.8, 6.0, 7.2, 7.4, 7.6, 8.8),
  decimalLatitude = c(1.0, 0.1, 2.3, 2.5, 2.7, 5.0, 7.1, 7.3, 6.5, 7.7)
)

# Build the range from the occurrences and the ecoregion layer.
range_obj <- get_range(
  occ_coord = occ,
  ecoreg = eco,
  ecoreg_name = "EcoRegion",
  verbose = FALSE
)

# Plot
terra::plot(
  range_obj$rangeOutput,
  col = "#3c8d5a",
  main = "A minimal ecoregion-constrained range"
)
graphics::points(occ$decimalLongitude, occ$decimalLatitude, pch = 4)
```

![](ecoregion-constrained-range-inference_files/figure-html/minimal-example-1.png)

Three practical points are worth noting here.

First,
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
accepts any set of occurrence coordinates as input via `occ_coord` — not
just a `getGBIF` object returned by
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md).
Any `data.frame` with `decimalLongitude`, `decimalLatitude` columns are
valid. This means museum records, citizen science exports,
expert-curated datasets, or coordinates from any other source can be
used directly, as long as they follow that column structure.

Second, custom ecoregions created with
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
can be passed directly into
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md).
This is useful for regional studies where global ecoregions are too
coarse.

Third,
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
returns a `getRange` object. The spatial output is stored in
`range_obj$rangeOutput`, the original inputs in `range_obj$init.args`,
and a short summary of what was done (extent, numbers of records set
aside or removed, distance and polygon type per ecoregion) in
`range_obj$diagnostics`:

Printing the object gives a short summary:

``` r

range_obj
#> gbif.range map: example_species (balanced)
#> 10 locations used, 0 outside, 0 isolated
#> 2 ecoregions, polygons (SpatVector)
#> See $rangeOutput, $diagnostics, $init.args
```

and the table per ecoregion is in `diagnostics`:

``` r

range_obj$diagnostics$ecoregions
#>   ecoregion locations buffer_km   type
#> 1         2         5       712   fill
#> 2         3         5       420 buffer
```

## Packaged versus custom ecoregions

Large-scale analyses usually rely on one of the packaged ecoregion
layers: terrestrial (*eco_terra*; Olson et al. 2001; The Nature
Conservancy 2009), marine (*eco_hd_marine*, recommended, and
*eco_marine*; Spalding et al. 2007, 2012; The Nature Conservancy 2012),
and freshwater (*eco_fresh*; Abell et al. 2008).

``` r

vapply(ecoreg_list, `[[`, character(1), "filename")
#> [1] "eco_terra"     "eco_fresh"     "eco_marine"    "eco_hd_marine"
```

The public pattern for a terrestrial analysis is:

``` r

# Read ecoregion
eco_terra <- read_ecoreg("eco_terra", save_dir = tempdir())

# Construct range (not run)
range <- get_range(
  occ_coord = obs,
  ecoreg = eco_terra,
  ecoreg_name = "ECO_NAME"
)
```

For marine species, `eco_hd_marine` covers coastal ecoregions and the
open ocean (pelagic provinces). Its archive holds two versions, and
[`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
provides both: polygons that are not clipped to the coast, so records on
the shore fall inside, and coast-clipped polygons, attached to the
first.
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
builds the range on the first and cuts the final range with the second,
so it holds no land:

``` r

eco_sea <- read_ecoreg("eco_hd_marine", save_dir = tempdir())
range_sea <- get_range(
  occ_coord = obs,
  ecoreg = eco_sea,
  ecoreg_name = "PROVINC"    # "ECOREGION" also works; open-ocean areas are then named unnamed_<row>
)
range_sea$diagnostics$coast_cut_km2   # land removed by the cut
```

In a test on 160 marine species (IUCN maps, balanced), this kept nearly
all records (0.2% outside the layer, against 15% with the coast-clipped
polygons alone) and gave the best agreement for pelagic species.
`eco_marine` (coastal ecoregions only, no open ocean) remains available;
its polygons extend over land and ranges built on it are not cut to the
sea.

Beyond the packaged layers, any polygon object can serve as the `ecoreg`
argument — a `SpatVector`, `sf`, or other spatial polygon class —
provided it contains a character column whose name is passed to
`ecoreg_name`. Habitat maps, expert-defined biogeographic units, and
bioregions derived from species composition data (Denelle et al. 2025)
therefore need no conversion step.

When no suitable polygon layer exists,
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
builds one by clustering raster data (Chauvier et al. 2021). Climate
layers are the most common input, but any spatially structured raster
works — species richness surfaces, biodiversity indices, habitat
suitability maps, or any combination of drivers thought to define
meaningful spatial units. This is typically the route for regional
analyses, where the packaged global layers are too coarse. Layers are
standardized before clustering (`standardize = TRUE`), so each one
weighs equally whatever its unit. Ready-made global layers are available
with
[`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
(see “Custom ecoregions from global layers” below).

The key trade-off is ecological detail versus robustness to sampling
density. Coarser ecoregions produce broader, smoother ranges. Finer
ecoregions can better capture regional structure, but they also make the
results more sensitive to local sampling gaps.

## A broad terrestrial workflow: *Panthera tigris*

Tiger occurrences are a good example of the broad terrestrial use case
for `gbif.range`. The workflow is straightforward: retrieve occurrences
with a coarse precision filter, load the terrestrial ecoregions of the
world, and infer the range inside those ecoregional boundaries.

``` r

# Step 1: download global tiger occurrences with a 100 km precision filter
obs_tiger <- get_gbif(
  sp_name = "Panthera tigris",
  grain = 100
)

# Step 2: load the packaged terrestrial ecoregion layer
eco_terra <- read_ecoreg("eco_terra", save_dir = tempdir())

# Step 3: infer the range with the default strategy ("balanced")
range_tiger <- get_range(
  occ_coord = obs_tiger,
  ecoreg = eco_terra,
  ecoreg_name = "ECO_NAME"
)
range_tiger   # short summary

# Plot
terra::plot(range_tiger$rangeOutput, col = "#238b45")
graphics::points(obs_tiger[, c("decimalLongitude", "decimalLatitude")],
  pch = 20, col = "#99340470", cex = 0.8)
```

![](../reference/figures/Part1_tiger_workflow.png)

This is the typical continental to global pattern. The ecoregion layer
is externally defined and ecologically interpretable, while the
occurrence filter is intentionally conservative. In practice, this is
the kind of workflow where `gbif.range` is most useful as a transparent
alternative to unconstrained geometric envelopes.

## The three strategies

`strategy` sets how far the range may extend beyond the records. The
same tiger records with each strategy:

``` r

strategies <- c("strict", "balanced", "inclusive")
tiger <- lapply(stats::setNames(strategies, strategies), function(s)
  get_range(obs_tiger, eco_terra, "ECO_NAME", strategy = s))

# Plot the three maps side by side
countries <- terra::vect(ext_file("world_countries.shp"))
e <- terra::ext(tiger$inclusive$rangeOutput) + 2
graphics::par(mfrow = c(1, 3))
for (s in strategies) {
  terra::plot(terra::crop(countries, e), col = "#bcbddc", main = s,
    mar = c(2, 2, 2, 1))
  terra::plot(merge_range(tiger[[s]]), col = "#238b45", border = NA, add = TRUE)
  graphics::points(obs_tiger[, c("decimalLongitude", "decimalLatitude")],
    pch = 20, col = "#99340470", cex = 0.8)
}
```

![](../reference/figures/Part2_strategies.png)

| `strategy` | What it does | When to use it |
|----|----|----|
| `"strict"` | stays close to the records, never fills beyond the buffer distance | you trust the records and prefer to miss some range rather than include false range |
| `"balanced"` (default) | extrapolates moderately | the general choice |
| `"inclusive"` | reaches furthest from the records | few or spatially biased records |

## Custom ecoregions from global layers

Ready-made global layers at ~5 km are available with
[`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md),
for any region. They are described in `env_list`:

``` r

env_tab <- do.call(rbind, lapply(names(env_list), function(n) data.frame(
  layer = n, group = env_list[[n]]$group,
  description = env_list[[n]]$description, unit = env_list[[n]]$unit)))
knitr::kable(env_tab)
```

| layer | group | description | unit |
|:---|:---|:---|:---|
| bio1 | climate | Mean annual temperature | degrees C |
| bio12 | climate | Annual precipitation | mm |
| bio4 | climate | Temperature seasonality (SD of monthly means) | degrees C |
| bio15 | climate | Precipitation seasonality (coefficient of variation) | % |
| ph | soil | Soil pH (H2O), mean 0-60 cm | pH |
| sand | soil | Soil sand content, mean 0-60 cm | % |
| fapar | vegetation | Potential natural vegetation fAPAR, annual mean | fraction |
| hfp | human | Human Footprint (2024) | index (0-50) |
| elevation | elevation | Land elevation and ocean depth (~2 km) | m |

[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
standardizes the layers before clustering, so each one weighs equally
whatever its unit. Elevation (last row) is not offered for clustering:
it is used by the elevation filter of
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
(below).

## A finer regional workflow: *Arctostaphylos alpinus* in the Alps

Here the issue is not worldwide coverage, but the opposite: the global
terrestrial ecoregions are too coarse for a mountain system with strong
local structure. A custom ecoregion layer is therefore built from
temperature and precipitation of
[`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
(CHELSA, Karger et al. 2017).

``` r

# Step 1: define the Alps study region and retrieve occurrences
alps_extent <- terra::vect(ext_file("shp_lonlat.shp"))
obs_arcto <- get_gbif("Arctostaphylos alpinus", geo = alps_extent, grain = 1)

# Step 2: temperature and precipitation for the Alps, and 200 custom ecoregions
env_alps <- read_env(c("bio1", "bio12"), extent = alps_extent)
eco_alps <- make_ecoreg(env_alps, nclass = 200)

# Step 3: infer the range with the three strategies (defined in the tiger example)
range_arcto <- lapply(stats::setNames(strategies, strategies), function(s)
  get_range(obs_arcto, eco_alps, "EcoRegion", strategy = s))

# Plot the two layers and the ecoregions
graphics::par(mfrow = c(1, 3))
terra::plot(env_alps[["bio1"]], main = "Temperature (degrees C)", mar = c(2, 2, 2, 4))
terra::plot(env_alps[["bio12"]], main = "Precipitation (mm)", mar = c(2, 2, 2, 4))
set.seed(1)
terra::plot(eco_alps, col = sample(grDevices::hcl.colors(200, "Spectral")),
  border = NA, main = "200 ecoregions made from both", mar = c(2, 2, 2, 4))
```

![](../reference/figures/Part2_global_layers.png)

Other layers can be added, for example soil:
`read_env(c("bio1", "bio12", "soil"))`.

``` r

# Plot the three ranges
alps_bg <- terra::crop(countries, terra::ext(env_alps))
graphics::par(mfrow = c(1, 3))
for (s in strategies) {
  terra::plot(alps_bg, col = "#e6e6ee", main = s, mar = c(2, 2, 2, 1))
  terra::plot(merge_range(range_arcto[[s]]), col = "#238b45", border = NA, add = TRUE)
  graphics::points(obs_arcto[, c("decimalLongitude", "decimalLatitude")],
    pch = 20, col = "#99340470", cex = 0.8)
}
```

![](../reference/figures/Part1_arcto_workflow.png)

`"strict"` stays close to the records and drops the isolated record in
the Po Valley; `"balanced"` and `"inclusive"` fill more.

This regional example shows why
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
is part of the main package workflow rather than an auxiliary
convenience. At small spatial extents, the ecological realism of the
range map often depends more on the choice of ecoregion layer than on
the strategy.

## Tuning the main range arguments

Beyond the strategy (above), the most important
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
arguments fall into three groups:

| Group | Arguments | Role |
|----|----|----|
| Strategy | `strategy` | How far the range may extend beyond the records: `"strict"`, `"balanced"` (default) or `"inclusive"`. One factor scales every distance of the method. |
| Elevation / depth | `elevation` | Optional: clip the range to the elevation band of the records (`TRUE` for ETOPO 2022, or your own DEM). |
| Output | `format`, `res` | Geometry type and, for rasters, resolution. Vector output suits exploratory work; gridded output is easier to stack across many species. |

Which group needs attention depends on scale. At broad scale the default
strategy is usually a reasonable starting point. At regional scale the
decisive settings often lie outside
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
altogether: the coordinate precision filter (`grain`) in
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
and the granularity (`nclass`) of the
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
layer.

Two manual overrides are described in
[`?get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
(Details): a fixed `buffer` in km for every ecoregion (no fill), and
`outliers = TRUE` to keep isolated records. They are meant for special
cases; the adaptive defaults are what was tested.

### Working with sparse data

With few records, the choice of strategy matters most:

- `"strict"` draws range only where records support it and removes
  doubtful isolated records; with very few records it gives small,
  patchy maps;
- `"balanced"` extrapolates moderately and is the recommended default;
- `"inclusive"` accepts one record as enough evidence and fills more
  widely.

[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
works from one record on; the range is then about the ecoregion(s)
holding it, depending on the strategy.

The ecoregion layer matters too: with coarse ecoregions, a few records
can claim large areas; with very fine ones, ranges follow the sampling.
The `diagnostics$ecoregions` table shows, for each occupied ecoregion,
how many locations it holds, the distance used, and whether it was
buffered, filled or taken whole. To judge a map built from few records,
use the jackknife of
[`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
(below 25 locations) or
[`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
(from 25 locations on); see “Evaluation workflows”.

### Elevation filter

Ecoregions are often large and span wide elevation ranges. The optional
elevation filter clips the range to the elevation band of the records
kept for the range (inside the ecoregions, not removed as isolated): the
0.5–99.5% quantiles of their elevations, widened by 100 m (min–max below
20 locations; nothing below 3), at the DEM’s own resolution. With
`elevation = TRUE`, ETOPO 2022 (land elevation and ocean depth, ~2 km,
~210 MB) is downloaded with `read_env("elevation")` (into
[`tempdir()`](https://rdrr.io/r/base/tempfile.html) for the session
unless `save_dir` or `options(gbif.range.save_dir = )` is set); at sea
it acts as a depth filter. Any DEM in longitude / latitude can be passed
instead.

A packaged ecoregion of the Alps holds valleys and summits alike, so the
filter removes the parts outside the elevations of the records. The same
records of *Arctostaphylos alpinus*, with the packaged terrestrial
ecoregions:

``` r

range_big <- get_range(obs_arcto, eco_terra, "ECO_NAME")
range_big_el <- get_range(obs_arcto, eco_terra, "ECO_NAME", elevation = TRUE)
range_big_el$diagnostics$elevation$band   # elevation band in m

# Plot both maps
graphics::par(mfrow = c(1, 2))
for (r in list(range_big, range_big_el)) {
  terra::plot(alps_bg, col = "#e6e6ee", mar = c(2, 2, 2, 1),
    main = if (is.null(r$diagnostics$elevation)) "eco_terra, elevation = NULL (default)" else "eco_terra, elevation = TRUE")
  terra::plot(merge_range(r), col = "#238b45", border = NA, add = TRUE)
  graphics::points(obs_arcto[, c("decimalLongitude", "decimalLatitude")],
    pch = 20, col = "#99340470", cex = 0.8)
}
```

![](../reference/figures/Part2_elevation.png)

It also removes the patch in the Po Valley, which comes from a single
doubtful record. With fine custom ecoregions based on climate (as
`eco_alps` above), the filter changes little, because these already
follow elevation.

## Evaluation workflows

The package provides three complementary checks, plus comparison with
independent maps.

**Jackknife (fewer than 25 locations).**
[`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
leaves each unique location out in turn, rebuilds the map from the
others and checks whether the left-out location falls inside. The mean
is the jackknife sensitivity.
[`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
switches to it automatically below 25 unique locations:

``` r

jk <- cv_range(range_object = range_obj)    # jackknife with few records
jk["Mean", "Sensitivity"]
```

**Robustness (25 locations or more).**
[`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
rebuilds the map from five random subsets of the records (each leaving
one fifth out) and returns the robustness index, the area included in
all rebuilt maps divided by the area included in at least one, and a map
of how often each cell is included:

``` r

rb <- robustness_range(range_tiger, seed = 1)
rb$index
terra::plot(rb$frequency,
  main = "Number of rebuilt maps including each cell (out of 5)")
# Original range on top
terra::plot(range_tiger$rangeOutput, add = TRUE, border = "red", lwd = 2)
```

In tests on IUCN species, the jackknife (below 25 records) and the
robustness index (above) tracked agreement with independent maps best.

**Cross-validation.**
[`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
with random or spatial-block folds scores held-out records against
background points:

``` r

cv_res <- cv_range(
  range_object = range_tiger,
  cv = "block-cv",
  nfolds = 5,
  nblocks = 6,          # 30 blocks (default)
  seed = 1
)
```

Treat it as a rough check. Random cross-validation hardly separates good
from poor maps. With spatial blocks, the verdict depends mainly on the
number of blocks: few large blocks hold out whole populations and test
whether the map reaches populations without records, which penalises
`"strict"` by design; many small blocks approach random
cross-validation.

[`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md)
compares saved range outputs with external validation layers. The
package includes a small validation example under `inst/extdata`:

``` r

# Set root
root_dir <- ext_file()

# Evaluate
res_eval <- evaluate_range(
  root_dir = root_dir,
  valData_dir = "SDM",
  ecoRM_dir = "EcoRM",
  print_map = FALSE,
  verbose = FALSE,
  valData_type = "TIFF"
)

# Summary
head(res_eval$df_eval)
```

Together, these checks help choose the strategy and the ecoregion layer
on well-documented taxa before applying the same workflow to data-poor
species. Refits use the arguments stored in the `getRange` object
(strategy, elevation filter, overrides).

## Reproducing older results

gbif.range 2.0.0 replaced the range method of earlier versions (outliers
and buffers in degrees, Gaussian-mixture / k-means clusters); its
arguments (`method`, `degrees_outlier`, `clust_pts_outlier`,
`buff_width_point`, `buff_incrmt_pts_line`, `buff_width_polygon`,
`dir_temp`) now stop with a message. To reproduce results obtained with
gbif.range \< 2.0.0, install that version:

``` r

remotes::install_version("gbif.range", "1.9.2")
```

## Take-home message

[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
is best understood as an ecological range-construction tool rather than
a pure hull algorithm: distances adapt to the species, ecoregions set
the limits, and the diagnostics show every choice. The strength of the
approach lies in combining occurrence geometry with eco-geographic
structure. The rest of the package, including GBIF retrieval and large
disk-based workflows, is built to feed that core mapping step in a
transparent and reproducible way.

## References

Abell, R., Thieme, M. L., Revenga, C., Bryer, M., Kottelat, M.,
Bogutskaya, N., … Petry, P. (2008). Freshwater ecoregions of the world:
a new map of biogeographic units for freshwater biodiversity
conservation. *BioScience*, 58(5), 403–414.
<https://doi.org/10.1641/B580507>

Chauvier, Y., Zimmermann, N. E., Poggiato, G., Bystrova, D., Brun, P., &
Thuiller, W. (2021). Novel methods to correct for observer and sampling
bias in presence-only species distribution models. *Global Ecology and
Biogeography*, 30(11), 2312–2325. <https://doi.org/10.1111/geb.13383>

Denelle, P., Leroy, B., & Lenormand, M. (2025). Bioregionalization
analyses with the bioregion R package. *Methods in Ecology and
Evolution*, 16, 496–506. <https://doi.org/10.1111/2041-210X.14496>

Hagen, O., Vaterlaus, L., Albouy, C., Brown, A., Leugger, F., Onstein,
R. E., Novaes de Santana, C., Scotese, C. R., & Pellissier, L. (2019).
Mountain building, climate cooling and the richness of cold-adapted
plants in the Northern Hemisphere. *Journal of Biogeography*, 46(8),
1792–1807. <https://doi.org/10.1111/jbi.13653>

Karger, D. N., Conrad, O., Böhner, J., Kawohl, T., Kreft, H.,
Soria-Auza, R. W., Zimmermann, N. E., Linder, H. P., & Kessler, M.
(2017). Climatologies at high resolution for the earth’s land surface
areas. *Scientific Data*, 4, 170122.
<https://doi.org/10.1038/sdata.2017.122>

Olson, D. M., Dinerstein, E., Wikramanayake, E. D., Burgess, N. D.,
Powell, G. V. N., Underwood, E. C., … Kassem, K. R. (2001). Terrestrial
ecoregions of the world: a new map of life on Earth. *BioScience*,
51(11), 933–938.
<https://doi.org/10.1641/0006-3568(2001)051%5B0933:TEOTWA%5D2.0.CO;2>

Spalding, M. D., Fox, H. E., Allen, G. R., Davidson, N., Ferdaña, Z. A.,
Finlayson, M., … Robertson, J. (2007). Marine ecoregions of the world: a
bioregionalization of coastal and shelf areas. *BioScience*, 57(7),
573–583. <https://doi.org/10.1641/B570707>

Spalding, M. D., Agostini, V. N., Rice, J., & Grant, S. M. (2012).
Pelagic provinces of the world: a biogeographic classification of the
world’s surface pelagic waters. *Ocean & Coastal Management*, 60, 19–30.
<https://doi.org/10.1016/j.ocecoaman.2011.12.016>

The Nature Conservancy (2009). Global Ecoregions, Major Habitat Types,
Biogeographical Realms and The Nature Conservancy Terrestrial Assessment
Units. Cambridge (UK): The Nature Conservancy.
<https://geospatial.tnc.org/datasets/b1636d640ede4d6ca8f5e369f2dc368b/about>

The Nature Conservancy (2012). Marine Ecoregions and Pelagic Provinces
of the World. Cambridge (UK): The Nature Conservancy.
<https://habitats.oceanplus.org>
