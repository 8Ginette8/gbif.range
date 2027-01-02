# gbif.range [<img src="man/figures/logo.png" align="right" width="150"/>](https://www.gbif.org)

[![Auto-Version](https://github.com/8Ginette8/gbif.range/actions/workflows/R-Package-Auto-Version.yml/badge.svg?branch=main)](https://github.com/8Ginette8/gbif.range/actions/workflows/R-Package-Auto-Version.yml)
[![R-CMD-check](https://github.com/8Ginette8/gbif.range/actions/workflows/R-CMD-check-month-test.yml/badge.svg?branch=main)](https://github.com/8Ginette8/gbif.range/actions/workflows/R-CMD-check-month-test.yml)
[![DOI](https://zenodo.org/badge/553057771.svg)](https://doi.org/10.5281/zenodo.20826609)
[![CRAN Version](https://www.r-pkg.org/badges/version/gbif.range)](https://CRAN.R-project.org/package=gbif.range)
[![Monthly Downloads](https://cranlogs.r-pkg.org/badges/gbif.range)](https://CRAN.R-project.org/package=gbif.range)
[![Total Downloads](https://cranlogs.r-pkg.org/badges/grand-total/gbif.range)](https://CRAN.R-project.org/package=gbif.range)


Species distributions are mostly mapped from expert ranges (for example, [IUCN](https://www.iucnredlist.org/resources/spatial-data-download) and [EUFORGEN](https://www.euforgen.org/species)) or species distribution models (SDMs). However, expert maps are missing for many rare and regional species and are often coarse, while SDMs need many records, technical expertise and many decisions.

**gbif.range** complements both by building ecologically informed range maps from sparse observations, from GBIF or from your own data. Its maps can be used where expert maps are missing or too coarse, and can constrain SDMs to realistic areas. By keeping each range within the ecoregions a species occupies, and adapting distances to its records, the method also agrees better with expert maps, on average, than traditional convex hulls. Users only choose an ecoregion layer and a strategy (strict, balanced or inclusive). The animation below shows the four steps for the tiger (*Panthera tigris*):

<p align="center"><picture><source media="(prefers-color-scheme: dark)" srcset="man/figures/how_it_works_dark.gif"><img src="man/figures/how_it_works.gif" width="75%" alt="How gbif.range works: records, isolated records set aside, occupied ecoregions, range map"/></picture></p>

1. **Get the records.** Observations are retrieved from the [Global Biodiversity Information Facility (GBIF)](https://www.gbif.org), synonyms included, and cleaned with 13 configurable filters. `get_doi()` gives a citable GBIF reference. You can also use your own observations: any table with `decimalLongitude` and `decimalLatitude` columns works.
2. **Set isolated records aside.** Isolated or misplaced records are left out, so that they do not inflate the range.
3. **Find the occupied ecoregions.** The remaining records are matched to terrestrial, marine or freshwater ecoregions, either built-in or custom.
4. **Build the range.** Each occupied ecoregion receives the part of the range its records support.

The package also includes:

- **Map validation:** a jackknife for sparse species, a robustness index, cross-validation, and evaluation against independent datasets.
- **Large-scale studies:** a disk-based pipeline that processes multi-species GBIF exports without memory limits.

For full documentation, workflows, and examples, visit the **[package website](https://8ginette8.github.io/gbif.range/)**.

## Installation

```r
# From CRAN
install.packages("gbif.range")

# From GitHub (development version)
remotes::install_github("8Ginette8/gbif.range", build_vignettes = TRUE)

# Load
library(gbif.range)
```

gbif.range 2.0.0 replaces the range method of earlier versions. To reproduce
results obtained with gbif.range < 2.0.0, install that version:
`remotes::install_version("gbif.range", "1.9.2")`.

## Quick example

```r
# Download Panthera tigris occurrences
obs_pt <- get_gbif(sp_name = "Panthera tigris")

# Load terrestrial ecoregions and build range map
eco_terra <- read_ecoreg(ecoreg_name = "eco_terra", save_dir = tempdir())
range_tiger <- get_range(occ_coord = obs_pt,
                         ecoreg = eco_terra,
                         ecoreg_name = "ECO_NAME",
                         strategy = "balanced",   # or "strict" / "inclusive"
                         format = "SpatRaster")

# How stable is the map when records are left out?
robustness_range(range_tiger, seed = 1)$index

# Plot range
countries <- terra::vect(
  system.file("extdata", "world_countries.shp", package = "gbif.range")
)
terra::plot(countries, col = "#bcbddc")
terra::plot(range_tiger$rangeOutput, col = "#238b45",
            add = TRUE, axes = FALSE, legend = FALSE)

# Visualise points
graphics::points(obs_pt[, c("decimalLongitude", "decimalLatitude")],
       pch = 20, col = "#99340470", cex = 1.5)
```

## Citation

Yohann Chauvier, Oskar Hagen, Stefan Pinkert, Camille Albouy, Fabian Fopp, Philipp Brun, Patrice Descombes, Florian Altermatt, Loic Pellissier, Katalin Csilléry. gbif.range: An R package to generate ecologically-informed species range maps from occurrence data with seamless GBIF integration. Authorea. June 30, 2025.
doi: [10.22541/au.175130858.83083354/v1](https://doi.org/10.22541/au.175130858.83083354/v1)
