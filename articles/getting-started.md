# Part 0: Getting Started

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

This vignette gives a high-level tour of `gbif.range` and covers the
three most common single-species workflows end to end:

- a **terrestrial** example (*Panthera tigris*) using
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md),
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md),
  and
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  with the packaged *eco_terra* ecoregions,
- a **marine** example (*Delphinus delphis*) where
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  switches to grid mode for many records,
- a **local** example (*Arctostaphylos alpinus* in the European Alps)
  showing how to build a custom ecoregion layer with
  [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md).

For deeper coverage of each topic, see the three focused vignettes:

- [`vignette("gbif-retrieval-and-taxonomy", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/gbif-retrieval-and-taxonomy.md)
  — taxonomy, filtering, thinning, and DOI generation,
- [`vignette("ecoregion-constrained-range-inference", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/ecoregion-constrained-range-inference.md)
  —
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  in depth, packaged and custom ecoregions, evaluation,
- [`vignette("large-downloaded-gbif-tables", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/large-downloaded-gbif-tables.md)
  — the disk-based batch workflow for large multi-species GBIF exports.

## Installation

``` r

install.packages("gbif.range")
library(gbif.range)
```

## Package overview

`gbif.range` provides a complete workflow from raw GBIF records to
ecologically informed range maps. Spatial operations throughout rely on
the `terra` package (Hijmans 2022). The main functions are:

| Function | Role |
|----|----|
| [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md) | Inspect the GBIF backbone taxon concept, synonyms, infra-specific taxa, and IUCN status |
| [`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md) | Estimate record volume before downloading |
| [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md) | Credential-free, synonym-aware occurrence download with 13 post-processing filters |
| [`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md) | Grid-based occurrence thinning |
| [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md) | Ecoregion-constrained range inference |
| [`merge_range()`](https://8ginette8.github.io/gbif.range/reference/merge_range.md) | Aggregate range geometry into one feature or by polygon id |
| [`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md) | Download and read packaged ecoregion files |
| [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md) | Build a custom ecoregion layer from any set of spatial raster layers |
| [`make_tiles()`](https://8ginette8.github.io/gbif.range/reference/make_tiles.md) | Generate GBIF-ready `POLYGON()` tiles for explicit tiling workflows |
| [`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md) | Create a citable GBIF-derived DOI for downloaded records |
| [`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md) | Validate a range map against user-supplied distribution data |
| [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md) | Cross-validate a [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md) output against its occurrence data (jackknife below 25 locations) |
| [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md) | Stability of a [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md) output when records are left out (robustness index, frequency map) |
| [`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md) | Ready-made global environmental layers for [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md), and the elevation layer |
| [`split_gbif_by_species()`](https://8ginette8.github.io/gbif.range/reference/split_gbif_by_species.md) | Stream a large downloaded GBIF table and write one file per species |
| [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md) | Build one range per species from per-species occurrence files |
| [`read_range_rds()`](https://8ginette8.github.io/gbif.range/reference/read_range_rds.md) | Read a `.rds` range file saved by [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md) |

## Terrestrial example: *Panthera tigris*

### Inspect the taxon concept

Before downloading,
[`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)
shows which accepted name and synonyms
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
will use internally, and retrieves the current IUCN Red List status from
the GBIF backbone.

``` r

# Accepted name and direct synonyms only (the default)
get_status("Panthera tigris")

# Also include infra-specific taxa (subspecies, varieties) —
# these are the keys actually used by get_gbif()
get_status("Panthera tigris", level = "children")
```

`level = "all"` additionally returns alternative name representations
for manual inspection, but those extra entries are not used for
occurrence retrieval.

### Download occurrences

``` r

obs_pt <- get_gbif(sp_name = "Panthera tigris")
```

With the default settings,
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
needs no GBIF account. It is built on top of `rgbif` and the GBIF APIs
(Chamberlain et al. 2022), harmonizes the query to the accepted GBIF
taxon key, picks a retrieval method (occurrence search, grid or GBIF
download) from the number of records and the study `grain` (see Part 1),
and runs 13 configurable post-processing filters based on custom logic
and `CoordinateCleaner` (Zizka et al. 2019). The function originates
from the occurrence retrieval workflow first employed in Chauvier et
al. (2021, *Ecological Monographs*).

``` r

countries <- terra::vect(
  ext_file("world_countries.shp")
)
terra::plot(countries, col = "#bcbddc")
graphics::points(obs_pt[, c("decimalLongitude", "decimalLatitude")],
       pch = 20, col = "#99340470", cex = 1.5)
```

![](../reference/figures/Part0_plot1.png)

Note that some records of likely captive individuals remain (e.g., in
Europe, the U.S., and South Africa) — the default
`CoordinateCleaner`-based filters do not remove all zoo or botanical
garden records. The
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
help page documents the available post-processing arguments for stricter
cleaning.

### Build the range map

[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
implements ecoregion-constrained range inference, an idea originally
developed by Hagen et al. (2019), and accepts any observations with
valid `decimalLongitude`, `decimalLatitude` columns:

``` r

# Download and read the packaged terrestrial ecoregions (The Nature Conservancy 2009)
eco_terra <- read_ecoreg(ecoreg_name = "eco_terra", save_dir = tempdir())

# Range (default strategy: "balanced")
range_tiger <- get_range(
  occ_coord = obs_pt,
  ecoreg = eco_terra,
  ecoreg_name = "ECO_NAME",
  format = "SpatVector"
)

# Plot
terra::plot(countries, col = "#bcbddc")
terra::plot(range_tiger$rangeOutput, col = "#238b45",
            add = TRUE, axes = FALSE, legend = FALSE)
```

![](../reference/figures/Part0_plot2.png)

All distances adapt to the species: isolated records far from the rest
(relative to the species extent) are removed, and each occupied
ecoregion receives a buffer, a fill or the whole ecoregion, set by how
many records it holds. `strategy` (`"strict"`, `"balanced"`,
`"inclusive"`) sets how far the range may extend beyond the records (see
Part 2), and `range_tiger$diagnostics` gives a short summary of what was
done — see
[`vignette("ecoregion-constrained-range-inference")`](https://8ginette8.github.io/gbif.range/articles/ecoregion-constrained-range-inference.md).
To reproduce results of gbif.range \< 2.0.0, whose method was replaced,
install that version: `remotes::install_version("gbif.range", "1.9.2")`.

Optionally, `format` controls the geometry type of the output range.
Three are available: `SpatVector`, `sf`, and `SpatRaster`. If polygons,
then `merge_range` can be optionally used to aggregate the geometry:

``` r

terra::plot(merge_range(range_tiger), col = "#238b45")
```

![](../reference/figures/Part0_plot3.png)

By default, the range output has its number of features defined by
`ecoreg_name` for exploratory purposes. If not needed, `merge_range` can
be applied to dissolve them into a single polygon.

## Marine example: *Delphinus delphis*

For species with many GBIF records,
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
switches method on its own. With the default `grain = 100` (km),
`method = "auto"` uses the occurrence search up to 10,000 records and
**grid mode** above: one point per occupied ~10 km cell of the GBIF
density map, with the number of records in column `n`. At this grain a
~10 km cell is much finer than the range map, so little is lost, and the
retrieval is much faster than fetching every record.

**Note:** record-level filters (`duplicates`, `centroids`, coordinate
uncertainty, …) cannot apply to grid cells. Use `method = "search"` (up
to 80,000 records) or `method = "download"` (GBIF account needed) if you
need every record; see Part 1.

``` r

# Automatic choice of method (grid for many records at grain = 100 km)
obs_dd <- get_gbif("Delphinus delphis")
attr(obs_dd, "method")

# level = "all" includes doubtful or provisional names for manual inspection
get_status("Delphinus delphis", level = "all")

# eco_hd_marine covers coastal ecoregions and the open ocean, and the range
# is cut to the sea. elevation = TRUE also keeps only the depths of the records
eco_sea <- read_ecoreg(ecoreg_name = "eco_hd_marine", save_dir = tempdir())
range_dd <- get_range(obs_dd, eco_sea, "PROVINC", elevation = TRUE)
range_dd$diagnostics$elevation$band   # depth band in m

# Plot
terra::plot(countries, col = "#bcbddc")
terra::plot(range_dd$rangeOutput, col = "#238b45", border = NA,
            add = TRUE, axes = FALSE, legend = FALSE)
graphics::points(obs_dd[, c("decimalLongitude", "decimalLatitude")],
       pch = 20, col = "#99340470", cex = 0.5)
```

![](../reference/figures/Part0_plot4.png)

`eco_hd_marine` is built for marine species:
[`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
returns its polygons not clipped to the coast, so records on the shore
are kept, together with the coast-clipped polygons that
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
uses to cut the final range to the sea. Coarser levels such as `"REALM"`
are possible, and `"ECOREGION"` also works, with open-ocean polygons
named `"unnamed_<row>"`. The resulting map follows the GBIF sampling
pattern: it can only cover areas where records exist. With
`elevation = TRUE`, only the depths of the records are kept (here about
-5,200 to 400 m), which removes the deep ocean basins. This takes about
7 minutes (the first call also downloads the ~210 MB elevation layer);
for coastal species, `eco_marine` is much faster.

## Available ecoregions

The `ecoreg_list` object lists all ecoregion files that can be
downloaded with
[`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md):

``` r

ecoreg_list
```

The packaged ecoregion layers and their available spatial levels are:

| Layer | `ecoreg_name` values | References |
|----|----|----|
| `eco_terra` — terrestrial | `"ECO_NAME"`, `"WWF_MHTNAM"`, `"WWF_REALM2"` | Olson et al. (2001); The Nature Conservancy (2009) |
| `eco_hd_marine` — marine ecoregions and pelagic provinces (recommended for marine species) | `"ECOREGION"` (no names in the open ocean), `"PROVINC"`, `"REALM"` | Spalding et al. (2007, 2012); The Nature Conservancy (2012) |
| `eco_marine` — marine coastal ecoregions (no open ocean) | `"ECOREGION"`, `"PROVINCE"`, `"REALM"` | Spalding et al. (2007); The Nature Conservancy (2012) |
| `eco_fresh` — freshwater | `"ECOREGION"` | Abell et al. (2008) |

Beyond the packaged layers,
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
accepts any polygon object as `ecoreg` — including habitat maps,
expert-defined units, or bioregions from species composition data
(Denelle et al. 2025) — as long as it has a named character column for
`ecoreg_name`. See Part 2 for full details on both.

## Local example: custom ecoregions with `make_ecoreg()`

For regional analyses the packaged ecoregions may be too coarse.
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
builds a custom ecoregion layer by k-medoid-based clustering of one or
more spatial raster layers (Chauvier et al. 2021, *Global Ecology and
Biogeography*). Any spatially structured raster variable can be used as
input — not just climate layers.

The example below first illustrates what a
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
output looks like with 10 classes over the European Alps, using two
CHELSA climate layers of
[`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
(Karger et al. 2017): mean annual temperature and annual precipitation,
at ~5 km:

``` r

alps <- terra::vect(ext_file("shp_lonlat.shp"))
clim_alps <- read_env(c("bio1", "bio12"), extent = alps)
eco_eg <- make_ecoreg(clim_alps, nclass = 10)
terra::plot(eco_eg, col = grDevices::rainbow(10))
```

![](../reference/figures/Part0_plot5.png)

For a real regional analysis, more classes are appropriate. The full
workflow with 200 classes and *Arctostaphylos alpinus*:

``` r

# 200 ecoregion classes from the same climate layers
my_eco <- make_ecoreg(clim_alps, nclass = 200)

# Download Arctostaphylos alpinus within the Alps bounding box
obs_arcto <- get_gbif(
  sp_name = "Arctostaphylos alpinus",
  geo     = alps,
  grain   = 1            # 1 km precision — appropriate for a local extent
)

# Build the range (always use 'EcoRegion' as ecoreg_name for make_ecoreg() output)
range_arcto <- get_range(
  occ_coord            = obs_arcto,
  ecoreg               = my_eco,
  ecoreg_name          = "EcoRegion",
  res                  = 0.05,        # 5 x 5 km output resolution
  format = "SpatRaster"
)

# Plot
alps_shp <- terra::crop(countries, terra::ext(clim_alps))
terra::plot(alps_shp, col = "#bcbddc")
terra::plot(range_arcto$rangeOutput,
  add = TRUE,
  col = "darkgreen",
  axes = FALSE,
  legend = FALSE
)
graphics::points(obs_arcto[, c("decimalLongitude", "decimalLatitude")],
       pch = 20, col = "#99340470", cex = 1)
```

![](../reference/figures/Part0_plot6.png)

Two design choices matter here. First, `grain = 1` keeps only records
with coordinate uncertainty ≤ 1 km; at larger scales the default 100 km
grain is appropriate, but for a small alpine extent it would retain too
many imprecise records. Second, the `res` argument sets the output
raster resolution, which can be about as fine as the climate layers (~5
km).

## Large downloaded GBIF tables

For multi-species analyses where GBIF data have already been downloaded
as a single large file, `gbif.range` provides a disk-based batch
workflow that avoids loading the full table into memory:

``` r

gbif_file <- ext_file("occ_example_4sps.csv")
split_dir <- file.path(tempdir(), "gbif_split")
range_dir <- file.path(tempdir(), "gbif_ranges")

# 1. Split the large table into one file per GBIF taxon key
split_summary <- split_gbif_by_species(
  input_file = gbif_file,
  outdir     = split_dir,
  chunk_size = 100,
  sep_in     = "\t",
  sep_out    = "\t",
  overwrite  = TRUE,
  verbose    = FALSE
)

# 2. Build one range per species from the per-species files
range_summary <- species_csvs_to_ranges(
  species_dir   = split_dir,
  ecoreg        = "eco_terra",
  ecoreg_name   = "ECO_NAME",
  outdir        = range_dir,
  range_save_as = "rds",
  overwrite     = TRUE,
  verbose       = FALSE
)

# 3. Read one saved range back from disk
rg <- read_range_rds(range_summary$range_file[1])
terra::plot(merge_range(rg), col = "darkblue")
```

![](../reference/figures/Part0_plot7.png)

## Next steps

The three focused vignettes cover each part of the workflow in depth:

- Part 1:
  [`vignette("gbif-retrieval-and-taxonomy", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/gbif-retrieval-and-taxonomy.md)
  —
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md),
  [`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md),
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md),
  [`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md),
  [`make_tiles()`](https://8ginette8.github.io/gbif.range/reference/make_tiles.md)
  and
  [`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md).
- Part 2:
  [`vignette("ecoregion-constrained-range-inference", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/ecoregion-constrained-range-inference.md)
  —
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md),
  strategies, sparse data, the elevation filter, the packaged and custom
  ecoregion options
  ([`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md),
  [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)),
  [`merge_range()`](https://8ginette8.github.io/gbif.range/reference/merge_range.md),
  and the checks
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md),
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
  and
  [`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md).
- Part 3:
  [`vignette("large-downloaded-gbif-tables", package = "gbif.range")`](https://8ginette8.github.io/gbif.range/articles/large-downloaded-gbif-tables.md)
  — the disk-based batch workflow built around
  [`split_gbif_by_species()`](https://8ginette8.github.io/gbif.range/reference/split_gbif_by_species.md),
  [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md)
  and
  [`read_range_rds()`](https://8ginette8.github.io/gbif.range/reference/read_range_rds.md).

## References

Abell, R., Thieme, M. L., Revenga, C., Bryer, M., Kottelat, M.,
Bogutskaya, N., … Petry, P. (2008). Freshwater ecoregions of the world:
a new map of biogeographic units for freshwater biodiversity
conservation. *BioScience*, 58(5), 403–414.
<https://doi.org/10.1641/B580507>

Chamberlain, S., Oldoni, D., & Waller, J. (2022). rgbif: interface to
the global biodiversity information facility API.
<https://doi.org/10.5281/zenodo.6023735>

Chauvier, Y., Zimmermann, N. E., Poggiato, G., Bystrova, D., Brun, P., &
Thuiller, W. (2021). Novel methods to correct for observer and sampling
bias in presence-only species distribution models. *Global Ecology and
Biogeography*, 30(11), 2312–2325. <https://doi.org/10.1111/geb.13383>

Chauvier, Y., Thuiller, W., Brun, P., Lavergne, S., Descombes, P.,
Karger, D. N., Renaud, J., & Zimmermann, N. E. (2021). Influence of
climate, soil, and land cover on plant species distribution in the
European Alps. *Ecological Monographs*, 91(2), e01433.
<https://doi.org/10.1002/ecm.1433>

Denelle, P., Leroy, B., & Lenormand, M. (2025). Bioregionalization
analyses with the bioregion R package. *Methods in Ecology and
Evolution*, 16, 496–506. <https://doi.org/10.1111/2041-210X.14496>

Hagen, O., Vaterlaus, L., Albouy, C., Brown, A., Leugger, F., Onstein,
R. E., Novaes de Santana, C., Scotese, C. R., & Pellissier, L. (2019).
Mountain building, climate cooling and the richness of cold-adapted
plants in the Northern Hemisphere. *Journal of Biogeography*, 46(8),
1792–1807. <https://doi.org/10.1111/jbi.13653>

Hijmans, R. J. (2022). terra: Spatial Data Analysis. R package version
1.6-7. <https://CRAN.R-project.org/package=terra>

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

Zizka, A., Silvestro, D., Andermann, T., Azevedo, J., Duarte Ritter, C.,
Edler, D., … Antonelli, A. (2019). CoordinateCleaner: Standardized
cleaning of occurrence records from biological collection databases.
*Methods in Ecology and Evolution*, 10(5), 744–751.
<https://doi.org/10.1111/2041-210X.13152>
