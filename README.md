# gbif.range [<img src="man/figures/logo.png" align="right" width="150"/>](https://www.gbif.org)

[![Auto-Version](https://github.com/8Ginette8/gbif.range/actions/workflows/R-Package-Auto-Version.yml/badge.svg?branch=main)](https://github.com/8Ginette8/gbif.range/actions/workflows/R-Package-Auto-Version.yml)
[![R-CMD-check](https://github.com/8Ginette8/gbif.range/actions/workflows/R-CMD-check-month-test.yml/badge.svg?branch=main)](https://github.com/8Ginette8/gbif.range/actions/workflows/R-CMD-check-month-test.yml)
[![DOI](https://zenodo.org/badge/553057771.svg)](https://doi.org/10.5281/zenodo.20826609)
[![CRAN Version](https://www.r-pkg.org/badges/version/gbif.range)](https://CRAN.R-project.org/package=gbif.range)
[![Monthly Downloads](https://cranlogs.r-pkg.org/badges/gbif.range)](https://CRAN.R-project.org/package=gbif.range)
[![Total Downloads](https://cranlogs.r-pkg.org/badges/grand-total/gbif.range)](https://CRAN.R-project.org/package=gbif.range)


Mapping species distribution mostly relies on expert ranges (for example, [IUCN](https://www.iucnredlist.org/resources/spatial-data-download) and [EUFORGEN](https://www.euforgen.org/species)) or predictive modeling. However, expert maps remain unavailable for many rare and regional species, while modelling workflows require advanced technical expertise and highly accurate, spatially continuous occurrence data that often demand intensive error-cleaning. The **gbif.range** R package overcomes these limitations by providing a user-friendly, integrated workflow to generate ecologically informed range maps from sparse observations: (1) records are retrieved from GBIF, (2) isolated or misplaced records are set aside, (3) the ecoregions occupied by the remaining records are identified, and (4) the range is built inside these ecoregions, each receiving the part its records support, with distances that adapt to the species' extent and record density.

<p align="center"><img src="man/figures/how_it_works.gif" width="75%" alt="How gbif.range works: records, isolated records set aside, occupied ecoregions, range map"/></p>

To streamline data acquisition, **gbif.range** handles synonym-aware [Global Biodiversity Information Facility (GBIF)](https://www.gbif.org) retrieval within GBIF's usage guidelines: the occurrence search for most species (capped at 80,000 records), a ~10 km grid of occupied cells from GBIF's density maps for species with many records, or a GBIF download with its own DOI when record-level detail is needed at fine grain. `get_doi()` turns any of these into a citable GBIF reference. The package also automates data curation via 13 custom and configurable `CoordinateCleaner` filters, and constrains estimated ranges using built-in or custom terrestrial, marine, and freshwater ecoregion layers to prevent over-prediction into non-viable habitats. For large-scale workflows, a dedicated disk-based pipeline processes multi-species exports without memory limits, while built-in checks (a jackknife for sparse species, a robustness index, cross-validation) and evaluation against independent datasets support map validation, offering a robust, low-barrier alternative to traditional modeling approaches.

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
