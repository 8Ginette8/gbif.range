# gbif.range: Tools for GBIF Retrieval and Ecoregion-Based Species Range Mapping

`gbif.range` provides a workflow to retrieve occurrence records from
GBIF, clean and filter them for spatial analyses, assemble or download
ecoregion layers, generate ecologically informed species range maps, and
evaluate the resulting maps against independent data.

## Details

The package is designed around a typical workflow: (1) inspect or
download GBIF records with
[`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md)
and
[`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md),
(2) retrieve taxonomic information with
[`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md),
(3) load packaged ecoregions with
[`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
or create custom ones with
[`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
(from layers of
[`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)),
(4) build range maps with
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md),
optionally clipped to the records' elevation band, and (5) check those
maps with
[`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
(jackknife with few records),
[`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
or
[`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md).

Additional helpers include
[`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md)
for creating GBIF-derived dataset DOIs,
[`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md)
for grid-based thinning,
[`make_tiles()`](https://8ginette8.github.io/gbif.range/reference/make_tiles.md)
for splitting study extents into GBIF-ready polygons, and a disk-based
workflow built around
[`split_gbif_by_species()`](https://8ginette8.github.io/gbif.range/reference/split_gbif_by_species.md),
[`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md),
and
[`read_range_rds()`](https://8ginette8.github.io/gbif.range/reference/read_range_rds.md)
for very large downloaded GBIF tables.

## See also

Useful links:

- <https://github.com/8Ginette8/gbif.range>

- <https://8ginette8.github.io/gbif.range/>

- Report bugs at <https://github.com/8Ginette8/gbif.range/issues>

## Author

**Maintainer**: Yohann Chauvier <yohann.chauvier@wsl.ch>
([ORCID](https://orcid.org/0000-0001-9399-3192))

Authors:

- Yohann Chauvier <yohann.chauvier@wsl.ch>
  ([ORCID](https://orcid.org/0000-0001-9399-3192))

- Oskar Hagen <oskar@hagen.bio>
  ([ORCID](https://orcid.org/0000-0002-7931-6571))

- Stefan Pinkert ([ORCID](https://orcid.org/0000-0002-8348-2337))

- Camille Albouy ([ORCID](https://orcid.org/0000-0003-1629-2389))

- Fabian Fopp ([ORCID](https://orcid.org/0000-0003-0648-8484))

- Philipp Brun ([ORCID](https://orcid.org/0000-0002-2750-9793))

- Patrice Descombes ([ORCID](https://orcid.org/0000-0002-3760-9907))

- Florian Altermatt ([ORCID](https://orcid.org/0000-0002-4831-6958))

- Loïc Pellissier ([ORCID](https://orcid.org/0000-0002-2289-8259))

- Katalin Csillery ([ORCID](https://orcid.org/0000-0003-0039-9296))

## Examples

``` r
# -------------------------------------------------------------------------
# 1. Minimal in-memory workflow with custom ecoregions
# -------------------------------------------------------------------------

# Create two simple environmental layers on a small synthetic study area.
r1 <- terra::rast(
  ncols = 20, nrows = 20, xmin = 0, xmax = 10, ymin = 0, ymax = 10
)
terra::values(r1) <- rep(seq(0, 1, length.out = 20), each = 20)
r2 <- terra::rast(r1)
terra::values(r2) <- rep(seq(0, 1, length.out = 20), times = 20)
env <- c(r1, r2)

# Derive custom ecoregions and define a small occurrence table in memory.
eco <- make_ecoreg(env = env, nclass = 4)
#> CLARA algorithm processing...
#> Generating polygons...
occ <- data.frame(
  decimalLongitude = c(0.5, 1.2, 2.4, 3.6, 2.8, 6.0, 7.2, 7.4, 7.6, 8.8),
  decimalLatitude = c(1.0, 0.1, 2.3, 2.5, 2.7, 5.0, 7.1, 7.3, 6.5, 7.7)
)

# Build the range directly from the occurrence table and ecoregions.
range_obj <- get_range(
  occ_coord = occ,
  ecoreg = eco,
  verbose = FALSE
)

# Plot the predicted range and overlay the occurrence points.
terra::plot(range_obj$rangeOutput, col = 3, main = "Range Map")
graphics::points(occ, pch = 4)


# \donttest{
# -------------------------------------------------------------------------
# 2. Typical online workflow with recent GBIF data
# -------------------------------------------------------------------------

# Download all GBIF occurrences for one species
obs <- get_gbif("Ailuropoda melanoleuca")
#> |--------------------------------------------|
#> | Total number (all records)    :        305 |
#> | Kept records                  :         70 |
#> |--------------------------------------------|
#> | Kept records according to parameters:
#> | spatial_issue = FALSE, has_xy = TRUE
#> Automatic choice: method = "search" (70 records; the limit is 10,000 for a grain of 10 km or more)
#> Downloading the GBIF records of Ailuropoda melanoleuca...
#> 70 records downloaded in 3.2 s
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

# Load a packaged terrestrial ecoregion layer
eco_terra <- read_ecoreg("eco_terra", save_dir = tempdir())

# Both calls above depend on remote services and return NULL or an empty
# table if those are unavailable, so guard the rest of this section
if (gbif_have(obs, eco_terra)) {

# Remove observation without data, i.e.,
# probably outdated for a threatned species such as the panda
obs <- obs[!is.na(obs$year), ]

# Inspect the GBIF backbone interpretation used by the package.
status <- get_status("Ailuropoda melanoleuca")
print(status)

# Build the range.
panda_range <- get_range(
  occ_coord = obs,
  ecoreg = eco_terra,
  ecoreg_name = "ECO_NAME"
)

# Plot the predicted terrestrial range and the GBIF occurrences.
terra::plot(
  merge_range(panda_range),
  col = 3,
  main = paste("Range:", obs$scientificName[1])
)
graphics::points(
  obs$decimalLongitude,
  obs$decimalLatitude,
  pch = 4,
  col = grDevices::rgb(1, 0, 1, 0.2)
)

}
#>                  canonicalName    rank gbif_key
#> 2433399 Ailuropoda melanoleuca SPECIES  2433399
#> 9387176 Aeluropus melanoleucus SPECIES  9387176
#> 9379787 Ailuropus melanoleucus SPECIES  9379787
#> 7888034     Ursus melanoleucus SPECIES  7888034
#>                               scientificName gbif_status      Genus  Family
#> 2433399 Ailuropoda melanoleuca (David, 1869)    ACCEPTED Ailuropoda Ursidae
#> 9387176 Aeluropus melanoleucus (David, 1869)     SYNONYM Ailuropoda Ursidae
#> 9379787 Ailuropus melanoleucus (David, 1869)     SYNONYM Ailuropoda Ursidae
#> 7888034       Ursus melanoleucus David, 1869     SYNONYM Ailuropoda Ursidae
#>             Order    Class   Phylum IUCN_status sp_nameMatch
#> 2433399 Carnivora Mammalia Chordata  VULNERABLE        INPUT
#> 9387176 Carnivora Mammalia Chordata  VULNERABLE        EXACT
#> 9379787 Carnivora Mammalia Chordata  VULNERABLE        EXACT
#> 7888034 Carnivora Mammalia Chordata  VULNERABLE        EXACT
#> ## Start of computation for species: Ailuropoda melanoleuca ###
#> 29 locations; 1 outside the ecoregions; 2 isolated (removed); extent 757 km
#> 4 occupied ecoregion(s): buffer = 3, fill = 1
#> ## End of computation for species: Ailuropoda melanoleuca ###


# -------------------------------------------------------------------------
# 3. Large downloaded GBIF table already stored on disk
# -------------------------------------------------------------------------

if (requireNamespace("data.table", quietly = TRUE)) {
  # Use the bundled GBIF-style example file as a stand-in for a large download.
  gbif_file <- system.file("extdata", "occ_example_2sps.csv", package = "gbif.range")

  # Keep each stage in its own temporary folder so outputs are easy to inspect.
  split_dir <- file.path(tempdir(), "gbif_pkg_split")
  occ_dir <- file.path(tempdir(), "gbif_pkg_occ_min")
  range_dir <- file.path(tempdir(), "gbif_pkg_ranges")

  # Remove earlier temporary outputs so rerunning the example starts cleanly.
  unlink(split_dir, recursive = TRUE)
  unlink(occ_dir, recursive = TRUE)
  unlink(range_dir, recursive = TRUE)

  # Split the input table into one occurrence file per speciesKey without
  # loading the full file into memory.
  split_summary <- split_gbif_by_species(
    input_file = gbif_file,
    outdir = split_dir,
    chunk_size = 10,
    sep_in = "\t",
    sep_out = "\t",
    overwrite = TRUE,
    verbose = FALSE
  )

  print(split_summary[, c("species_name", "n_records", "species_file")])

  # The batch step resolves "eco_terra" with read_ecoreg(), so it needs the
  # remote source to be reachable.
  if (gbif_have(read_ecoreg("eco_terra", save_dir = tempdir()))) {

  range_summary <- species_csvs_to_ranges(
    species_dir = split_dir,
    ecoreg = "eco_terra",
    ecoreg_name = "ECO_NAME",
    outdir = range_dir,
    occ_outdir = occ_dir,
    occ_save_as = "tsv",
    range_save_as = "rds",
    sep_in = "\t",
    overwrite = TRUE,
    format = "SpatVector",
    verbose = FALSE
  )

  print(range_summary[, c("species_name", "n_points", "range_file")])

  # Read the saved ranges back from disk and plot both species together.
  range_one <- read_range_rds(range_summary$range_file[1])
  range_two <- read_range_rds(range_summary$range_file[2])

  combined_ext <- terra::ext(
    min(terra::xmin(range_one$rangeOutput), terra::xmin(range_two$rangeOutput)),
    max(terra::xmax(range_one$rangeOutput), terra::xmax(range_two$rangeOutput)),
    min(terra::ymin(range_one$rangeOutput), terra::ymin(range_two$rangeOutput)),
    max(terra::ymax(range_one$rangeOutput), terra::ymax(range_two$rangeOutput))
  )

  terra::plot(combined_ext, col = NA, legend = FALSE)
  terra::plot(range_one$rangeOutput, col = grDevices::rgb(0.1, 0.6, 0.2, 0.5), add = TRUE)
  terra::plot(range_two$rangeOutput, col = grDevices::rgb(0.8, 0.3, 0.1, 0.5), add = TRUE)

  }
}
#>      species_name n_records
#> 2 Crocuta crocuta        20
#> 1   Hyaena hyaena        20
#>                                                                        species_file
#> 2 /tmp/RtmpoFc0BP/gbif_pkg_split/occurrences_speciesKey_5218781_Crocuta_crocuta.csv
#> 1   /tmp/RtmpoFc0BP/gbif_pkg_split/occurrences_speciesKey_5218777_Hyaena_hyaena.csv
#>      species_name n_points
#> 1   Hyaena hyaena       20
#> 2 Crocuta crocuta       20
#>                                                                     range_file
#> 1   /tmp/RtmpoFc0BP/gbif_pkg_ranges/range_speciesKey_5218777_Hyaena_hyaena.rds
#> 2 /tmp/RtmpoFc0BP/gbif_pkg_ranges/range_speciesKey_5218781_Crocuta_crocuta.rds
#> Note: the ecoregion layer was not saved in the file. Give it with read_range_rds(file, ecoreg = ...) before calling cv_range() or robustness_range().
#> Note: the ecoregion layer was not saved in the file. Give it with read_range_rds(file, ecoreg = ...) before calling cv_range() or robustness_range().


# }
```
