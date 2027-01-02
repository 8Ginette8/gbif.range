# Changelog

## gbif.range 2.0.0

Thanks to [@hyoved](https://github.com/hyoved) and
[@ManonGros](https://github.com/ManonGros) for their reports.

### Upgrading from 1.9.2

- These calls now stop with a message:
  - `get_gbif(occ_samp = )` and `get_gbif(should_use_occ_download = )`:
    use `method =` instead.
  - [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
    with the removed arguments `method`, `degrees_outlier`,
    `clust_pts_outlier`, `buff_width_point`, `buff_incrmt_pts_line`,
    `buff_width_polygon` and `dir_temp`.
  - [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
    with arguments given by position after the 3rd (`strategy` is now
    4th). Named arguments work as before.
- These defaults give different results:
  - [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md):
    with more than 10,000 records at a `grain` of 10 km or more,
    `method = "auto"` returns grid cells (columns `input_search`,
    `decimalLongitude`, `decimalLatitude`, `n`) instead of records.
    Scripts that use other columns (e.g. `year`) need
    `method = "search"` or `"download"`.
  - [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
    uses the new algorithm (`strategy = "balanced"` by default).
  - [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
    standardizes the layers (`standardize = TRUE`).
  - [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
    uses `nblocks = 6` (was 2).
  - [`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md)
    metrics are corrected (see below).
  - `establishment` also keeps `"spreading"` and `"naturalized"`
    records.
- rgbif \>= 3.9.0 is required.

### Retrieval (`get_gbif()`), answering GBIF issue [\#27](https://github.com/8Ginette8/gbif.range/issues/27)

- New `method` argument: `"auto"` (default), `"search"`, `"download"` or
  `"grid"` ([\#27](https://github.com/8Ginette8/gbif.range/issues/27),
  [@ManonGros](https://github.com/ManonGros)).
  - `"auto"`, records counted within `geo`: with `grain` \>= 10 km,
    search up to 10,000 records and grid above; with `grain` \< 10 km,
    search up to 80,000 records and download above. The choice is
    printed and stored in `attr(x, "method")` (empty outputs included).
    Without the `protolite` package, `"auto"` uses search instead of
    grid up to 80,000 records, with a message. With `has_xy` not `TRUE`,
    `"auto"` uses search up to 80,000 records and download above, at any
    grain.
  - `"search"` is capped at 80,000 records, to keep it reasonably fast;
    above that, use `"grid"` or `"download"`. Earlier versions could go
    past GBIF’s 100,000-record search limit by tiling.
  - `"grid"`: one point per occupied ~10 km cell of the GBIF density
    map, with the record count in column `n`. Only the taxon, `basis`,
    `time_period` and `geo` apply; a warning names the record-level
    filters that were ignored. With `time_period`, records without a
    year are left out (GBIF’s year filter), unlike search and download,
    which keep them. The contributing datasets are kept in
    `attr(x, "datasets")`. Needs the `protolite` package.
  - `"download"`: a GBIF download (account needed, checked before any
    request); the download key and DOI are kept as attributes.
- Faster search: windows built from one density map instead of repeated
  `occ_count()` calls, two pages in flight (one at a time after an HTTP
  429), a failed page retried on its own with back-off (`Retry-After`
  respected), no fixed pauses, User-Agent set; `ntries` also applies to
  the density-map tiles, and GBIF’s “too many requests” waits are
  reported only with `verbose = TRUE`. A request that still fails after
  `ntries` attempts gives one warning naming the species, its taxonKey,
  the attempts and the HTTP cause (`error_skip = TRUE`), or an error
  with that text. *Lynx lynx* (94k records): 19.7 min in 1.9.2, 8.4 min
  now.
- Name matching is pinned to the GBIF Backbone. rgbif \>= 3.9 matches
  against Catalogue of Life by default, which returned 0 records for
  direct requests. Backbone synonyms are now included as in rgbif \< 3.9
  (e.g. 39 instead of 38 records for *Ailuropoda melanoleuca*).
- `geo`: only its bounding box is used, for every method (unchanged from
  1.9.2; now documented). Records outside a polygon are not removed:
  clip the output if needed.
- `geo` in a projected CRS (e.g. a SpatVector in UTM) is now converted
  to lon/lat (EPSG:4326) before its bounding box is taken; 1.9.2 used
  the projected coordinates as if they were degrees. `SpatialPolygons` /
  `SpatialPolygonsDataFrame` inputs are now accepted (1.9.2 rejected
  them because of misspelled class names).
- [`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md)
  uses the same name matching and counts as
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md).
- `establishment`: GBIF’s values `"spreading"` and `"naturalized"` are
  now accepted and kept by default (free-living populations); 1.9.2
  dropped them silently and could not select them. The duplicated
  `"released"` was removed from the allowed values.

### Citation (`get_doi()`)

- One derived-dataset DOI for all methods: grid outputs are cited from
  `attr(x, "datasets")`, search and download outputs from `datasetKey`;
  outputs of different methods can be mixed (record counts are summed by
  dataset). With exactly one download among the inputs, the derived
  dataset links back to its download DOI; with several downloads, their
  DOIs are added at the end of the description (“… Based on GBIF
  downloads 10.15468/dl.aaa, 10.15468/dl.bbb.”). Download outputs also
  keep their own DOI in `attr(x, "download_doi")`.

### Range maps (`get_range()`)

- New method (breaking): one setting, `strategy = "balanced"` (default),
  `"strict"` or `"inclusive"`. All distances are in km and scale with
  the species extent; isolated records are removed by one rule; each
  occupied ecoregion gets a buffer or a fill set by how many records it
  holds compared with the species’ density; the whole ecoregion is taken
  when the distance spans it. Algorithm in
  [`?get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  (Details).
- The method of gbif.range \< 2.0.0 is removed, with its arguments
  (`degrees_outlier`, `clust_pts_outlier`, `buff_width_point`,
  `buff_incrmt_pts_line`, `buff_width_polygon`, `dir_temp`): giving one
  stops with a message. To reproduce results of earlier versions,
  install gbif.range 1.9.2:
  `remotes::install_version('gbif.range', '1.9.2')`. `strategy` is now
  the 4th argument. The internal `conv_function()` is removed, and
  `mclust`, `ClusterR` and `geometry` are no longer needed.
- Isolation also removes far clusters: groups of records beyond half the
  species extent that hold \< 1% of the locations and cover \< 10
  occupied cells (e.g. zoo records of the tiger in Brazil and Europe,
  which shielded each other). IUCN test on 857 species: TSS +0.001 for
  each strategy; 4-8% of species change.
- Two manual overrides (in
  [`?get_range`](https://8ginette8.github.io/gbif.range/reference/get_range.md),
  Details): `buffer` (one distance in km for every ecoregion, no fill)
  and `outliers = TRUE` (keep isolated records; default `FALSE` removes
  them, like `duplicates`, `absences` and `centroids` in
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md),
  where `TRUE` means keep).
- Works from one record on (1.9.2 stopped below 6 records with the
  defaults); records outside every ecoregion are set aside first and
  reported.
- Printing a `getRange` object (typing its name) shows a short summary
  (species and strategy, locations used / outside / isolated, ecoregions
  and output type) instead of every record; the fields are unchanged.
- New `diagnostics` field in the output, a short summary of what was
  done: strategy, extent, number of locations, of locations outside the
  ecoregions and of isolated ones removed, and per occupied ecoregion
  the locations, the distance used (`buffer_km`) and the type
  (`"buffer"`, `"fill"` or `"whole"`); `coast_cut_km2` and `elevation`
  only when used.
- Only the invalid geometries of the ecoregions holding records are
  repaired, and ecoregions are merged by name (the layer is used as
  given).
- Marine ranges with `eco_hd_marine` are built on its polygons not
  clipped to the coast (records on the shore are kept) and cut with its
  coast-clipped polygons (no land); `read_ecoreg("eco_hd_marine")`
  provides both and
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  does this automatically.
- New optional elevation / depth filter, `elevation` (off by default):
  `TRUE` uses ETOPO 2022 (land elevation and ocean depth, ~2 km) from
  `read_env("elevation")`; a user `SpatRaster` (lon/lat, m) also works.
  The range is clipped to the DEM cells within the records’ band:
  0.5-99.5% quantiles of the elevations of the unique locations kept for
  the range (inside the ecoregions, not removed as isolated) +/- 100 m
  (min-max below 20 locations; no filter below 3). The band and the area
  removed are kept in `diagnostics$elevation`.
- [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  and
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
  refit with the stored arguments (strategy, overrides, elevation
  filter).
- Records inside an ecoregion polygon without a name (`NA` or `""` in
  `ecoreg_name`, e.g. the pelagic provinces of `eco_hd_marine` at the
  `"ECOREGION"` level) are kept: each such polygon is its own ecoregion,
  named `"unnamed_<row>"`, with a message (before, they were dropped as
  if outside every ecoregion).
- Coordinates are checked: text stops with a clear error; `NA`, infinite
  and out-of-range values (beyond +/-180 / +/-90) are removed and
  counted in a message (not counted as outside the ecoregions).
- An `ecoreg` layer (and its coast-clipped polygons) in another
  coordinate system is projected to longitude / latitude; a layer
  without one is taken as longitude / latitude when its coordinates fit,
  otherwise it stops.
- `res` must be above 0 and at most 1 (a negative value crashed R); the
  help says the grid has a whole number of cells per degree (0.3 gives
  0.333).
- `format = "SpatRaster"` never returns an empty raster: a range smaller
  than one cell keeps the cells it touches (with a message).
- A non-text `strategy` (old call by position, e.g.
  `get_range(occ, eco, "ECO_NAME", 5, 4)`) stops with a clear message.
- A user elevation raster whose extent does not cover the whole range
  gives one warning (the range outside it is removed, as before); not
  for `elevation = TRUE`, and not repeated in
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  folds.
- `elevation = FALSE` is the same as `NULL` (no filter), also in the
  stored `init.args`.
- The progress message counts the occupied ecoregions by the same three
  types as `diagnostics$ecoregions` (buffer, fill, whole), each once.

### Evaluation (`cv_range()`, `robustness_range()`)

- [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  uses a jackknife below 25 unique locations (or with
  `cv = "jackknife"`): each location is left out in turn and checked
  against the range rebuilt without it; the mean is the jackknife
  sensitivity. This also fixes the failure with few records (folds
  without presences in 1.9.2).
- [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  gains `seed` (repeatable folds; the global random state is restored)
  and stores the strategy used in `attr(x, "cv")`.
- [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md):
  default `nblocks = 6` (30 spatial blocks with 5 folds; 10 in 1.9.2).
  The block-CV verdict depends mainly on the number of blocks: few large
  blocks test reaching populations without records (which penalises
  `strategy = "strict"` by design), many small blocks approach random CV
  (3 Australian species, strict: held-out sensitivity 0.32-0.62 with 10
  blocks, 0.60-0.74 with 30, 0.81-0.87 with 50).
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
  and the jackknife are the main checks.
- New
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md):
  rebuilds the map `nfolds` times (default 5 random folds over unique
  locations; `cv = "block-cv"` for spatial blocks, `nblocks = 6` as in
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)),
  and returns the robustness index (area in all rebuilt maps / area in
  at least one) and the frequency map. In tests on IUCN species, the
  robustness index (25 records or more) and the jackknife (fewer)
  tracked agreement with independent maps best; random cross-validation
  scores did not.
- Spatial blocks (`cv = "block-cv"`,
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  and
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md))
  hold at least 4 unique locations each: with fewer than
  `4 * nfolds * nblocks` locations, `floor(locations / 4)` blocks are
  used (at least `nfolds`), with a message. This fixes
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  stopping in
  [`cluster::clara()`](https://rdrr.io/pkg/cluster/man/clara.html) with
  25-30 records, and
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
  no longer stops below 120 locations. `nfolds` must be a whole number
  of 2 or more.
- Refits of a range without its ecoregion layer (or its elevation
  raster), e.g. read from an `.rds` file, stop with a message pointing
  to `read_range_rds(file, ecoreg = , elevation = )` (it was a terra
  error).
- Block folds are found ~8x faster
  ([`make_blocks()`](https://8ginette8.github.io/gbif.range/reference/make_blocks.md):
  the search over the last 6 clusters no longer calls
  [`stats::aggregate()`](https://rdrr.io/r/stats/aggregate.html)); folds
  are identical.

### Environmental layers and custom ecoregions

- New
  [`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
  and `env_list`: ready-made global layers for
  [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
  at ~5 km (climate: mean annual temperature, annual precipitation,
  temperature and precipitation seasonality, CHELSA V2.1; soil: pH and
  sand 0-60 cm, SoilGrids 2.0; natural vegetation fAPAR; Human Footprint
  2024), plus ETOPO 2022 elevation and ocean depth at ~2 km for the
  elevation filter. Files (3 to 11 MB; elevation ~210 MB) are downloaded
  from the GitHub release `env-layers-v1.0` into the ecoregion save
  folder (with the default
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html), for the R session
  only, as the download message says); `extent` crops to a bounding box,
  also from objects in another projection, and is checked before any
  download; values are returned in real units. Returns `NULL` with a
  message when the download fails.
- [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
  now standardizes each layer (mean 0, SD 1) before clustering
  (`standardize = TRUE`). Behaviour change: in 1.9.2 raw values were
  clustered, so layers with large values (e.g. precipitation in mm)
  dominated (Australia, 20 classes: variation in temperature explained
  0.36 -\> 0.95, precipitation 0.99 -\> 0.91). Use `standardize = FALSE`
  for the 1.9.2 behaviour.
- [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
  with a projected `env` (not longitude / latitude) returns its polygons
  in longitude / latitude (EPSG:4326), so
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  can use them (before,
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  stopped with “No occurrences within ecoregions”); the `"SpatRaster"`
  output keeps the projection and its layer is named `"EcoRegion"` (it
  took the first input layer’s name). Lon/lat inputs give the same
  polygons as before.
- [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md)
  checks `standardize` (e.g. `"yes"` or `NA` meant `FALSE`), and, when
  `path` is given, stops before clustering if `name` is empty (it wrote
  a hidden `.shp`) or the folder does not exist; error messages name
  `env` and `nclass` (they said `ras` and `nclust`).

### Ecoregion layers

- `read_ecoreg("eco_hd_marine")` works: the layer unzips into nested
  folders and holds two shapefiles, so 1.9.2 found none, downloaded the
  layer again on every call and returned `NULL`. Shapefiles in
  sub-folders are now found for every layer.
- `eco_hd_marine` (marine ecoregions and pelagic provinces) is the
  recommended marine layer.
  [`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
  returns its polygons not clipped to the coast, with the coast-clipped
  ones in `attr(x, "coast_clipped")` (new `shp` and `coast` fields of
  `ecoreg_list`);
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  builds on the first and cuts with the second, and warns when a layer
  with the `eco_hd_marine` fields comes without the coast-clipped
  polygons. Test on 160 marine species (IUCN maps, balanced): 0.2% of
  locations outside the layer vs 15% with the coast-clipped polygons
  alone; TSS 0.36 -\> 0.41. `eco_marine` (coastal ecoregions only, no
  open ocean) remains available.
- [`?read_ecoreg`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
  lists the levels of each layer; `eco_hd_marine` uses `"PROVINC"` (not
  `"PROVINCE"`), and its `"ECOREGION"` is empty for pelagic provinces.
- Layers are returned as published (no geometry repair).
- [`get_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/get_ecoreg.md)
  allows downloads up to 20 minutes (R’s default timeout is 60 s;
  `eco_hd_marine` is ~180 MB), as
  [`read_env()`](https://8ginette8.github.io/gbif.range/reference/read_env.md)
  does.
- [`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
  checks `format` (`"SpatVector"` or `"sf"`) before any download.
- [`get_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/get_ecoreg.md):
  a damaged or non-zip download gives a message, is removed with
  anything it partly unpacked (existing files are kept), and
  [`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
  then returns `NULL` as for a failed download; a wrong layer name gives
  one message listing the available layers (it was repeated once per
  layer).
- [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md)
  with a built-in layer name that can’t be downloaded stops once, before
  the species loop and before any existing output is removed (it gave an
  `"error"` row for every species).

### Other changes

- [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  stops on an unknown argument (for example a misspelled
  `occ_download_user`) and names it, instead of ignoring it; `...` still
  passes
  [`CoordinateCleaner::cd_round()`](https://ropensci.github.io/CoordinateCleaner/reference/cd_round.html)
  arguments. An empty
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  output prints one line with the reason (for example missing GBIF
  credentials) instead of its empty columns; the object is unchanged.
- Console messages are shorter and plainer, with no empty lines. In an
  interactive session with `verbose = TRUE`, long steps show one line,
  `running \ 45%`, with the share done (records or map tiles in
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md),
  ecoregions in
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md),
  folds or maps in
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  and
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md),
  species in
  [`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md)
  and
  [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md)).
  It is erased when done and never shown in scripts or reports.
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  and
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md)
  no longer print `...fold1...fold2`, `...location1` or `...map1`.
- `obs_filter(threshold = )` counts records from column `n` for grid
  outputs.
- [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md)
  stops at once when given a
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  argument removed in 2.0.0 (before, every species failed with that
  error after the run). `range_save_as` now sets the format: `"tif"`
  uses `format = "SpatRaster"` when no `format` is given, and a `format`
  that does not fit the file type (raster to `"gpkg"`, polygons to
  `"tif"`) stops at once instead of failing for every species. Its
  `.rds` range files also keep
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)’s
  `diagnostics` (restored by
  [`read_range_rds()`](https://8ginette8.github.io/gbif.range/reference/read_range_rds.md);
  `NULL` for older files) and leave out an `elevation` `SpatRaster` (it
  cannot be saved, like `ecoreg`). New
  `read_range_rds(file, ecoreg = , elevation = )` arguments put these
  layers back, so the result goes straight to
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md)
  or
  [`robustness_range()`](https://8ginette8.github.io/gbif.range/reference/robustness_range.md);
  a note names a layer that was not saved and not given.
- New dependencies: `curl`, `jsonlite` (Imports); `protolite`, and
  `callr`, `httpuv`, `withr` for the tests (Suggests). `rgbif` (\>=
  3.9.0) is now required.

### Removed arguments

- `occ_samp` is removed (it kept the first records of each tile, not a
  sample): giving it stops with a message. Use `method = "grid"` for
  species with many records.
- `should_use_occ_download` is removed: giving it stops with a message.
  Use `method = "download"` instead of `TRUE`.

### Bug fixes

- [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md):
  when the input was not found as is, every letter `x` of the returned
  names became the hybrid sign (`"Salix alba"` -\> `"Sali×alba"`); only
  a stand-alone `x` / `×` counts now, and only for matching (the
  returned names are not changed). An empty IUCN answer gives
  `"NOT_FOUND"` (without a warning) and `level = "all"` without related
  names gives no `RELATED` rows (both stopped with an error). Synonym
  and children lists are no longer cut at 100 names (`limit = 1000`),
  and rgbif’s “out-of-date GBIF Backbone” warning (rgbif 3.9.0) is no
  longer repeated at each request.
- Name matching is shared by
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md),
  [`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md)
  and
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md),
  so they choose the same name: with an accepted name and a synonym in
  different families, the accepted one is used, with a message
  ([`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)
  returned no match). A failed name request (e.g. no connection) gives a
  message and the empty output instead of an error
  (`get_gbif(error_skip = FALSE)` still stops). Giving several names in
  `sp_name` stops with “Give one species name at a time”.
- Name matching: `rank`, `phylum`, `class`, `order` and `family` were
  ignored for ambiguous names (also in 1.9.2), because GBIF then returns
  a first row with matchType `"NONE"` before the candidates; they are
  now applied (e.g. `family = "Salicaceae"` gives *Salix alba* L.). When
  several accepted species share the name (in different families, or in
  the same family), nothing is chosen: the output is empty, with one
  message saying which families or names to choose from.
- [`make_tiles()`](https://8ginette8.github.io/gbif.range/reference/make_tiles.md):
  a projected `geo` is converted to longitude / latitude (it gave tiles
  in metres); `ntiles` below 1 stops; the help says it is rounded down
  to a square number (20 gives 16).
- [`make_blocks()`](https://8ginette8.github.io/gbif.range/reference/make_blocks.md):
  clear errors when `nblocks` is below `nfolds` (fewer folds were made
  silently) or there are too few points (“10 blocks need at least 40
  points, you have 30”); the grid search no longer prints “… function
  evaluations required” (also from `cv_range(verbose = FALSE)`).
- `absences = TRUE` never returned absences (rgbif’s search default is
  `occurrenceStatus = PRESENT`).
- Window discovery with `occ_count()` (the fallback when the density map
  can’t be used): valid windows could be silently dropped when a split
  failed (a `NULL` removal applied to the wrong list, 1.9.2 line 701),
  and one failed tile count stopped the whole retrieval
  ([`try()`](https://rdrr.io/r/base/try.html) inside
  `vapply(numeric(1))`); a failed count now counts as 0.
- `has_xy = FALSE` (or `NULL` without `geo`) with more than 10,000
  records returned no records without coordinates: the query was split
  by area, and such records lie in no area. The query is no longer split
  in that case.
- A worldwide `occ_download()` failed (empty geometry predicate)
  ([\#30](https://github.com/8Ginette8/gbif.range/issues/30),
  [@hyoved](https://github.com/hyoved)).
- `establishment` did nothing for downloads: GBIF’s download format
  (SIMPLE_CSV) has no `degreeOfEstablishment` column, so every record
  was kept, including captive or cultivated ones. The filter is now
  applied by GBIF in the download request (selected values or no value,
  as for search); the filter log shows 0 at the establishment step for
  downloads. `acceptedScientificName`, `acceptedTaxonKey`, `country` and
  `taxonomicStatus` are also not in that format and are `NA` for
  downloads (now documented).
- [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md):
  one species that fails
  (e.g. [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  stops because no record lies within the ecoregions) no longer stops
  the run: it is skipped with a message and listed in the summary with
  `range_file = NA`. New summary column `status`: `"ok"`,
  `"skipped: no valid coordinates"` or `"error: <message>"`. Species
  without valid coordinates (missing, non-numeric or out of range) are
  now listed too (they stopped the run with an error before)
  ([\#31](https://github.com/8Ginette8/gbif.range/issues/31),
  [\#29](https://github.com/8Ginette8/gbif.range/issues/29),
  [@hyoved](https://github.com/hyoved)).
- [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md):
  range files and the summary take the species name of the split files
  (`..._Crocuta_crocuta.rds`, not
  `..._Crocuta_crocuta_Erxleben_1777.rds`)
  ([\#29](https://github.com/8Ginette8/gbif.range/issues/29)).
- [`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md):
  records outside `grid` gave one row with `NaN` coordinates per
  species; they are now dropped, with a message giving their number
  ([\#29](https://github.com/8Ginette8/gbif.range/issues/29)).
- [`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md)
  ([\#28](https://github.com/8Ginette8/gbif.range/issues/28)):
  - Maps with different extents: the no-data mask of the validation map
    was applied on a different grid, so the metrics could be wrong (TSS
    could change sign). The mask is now built after the maps are
    aligned.
  - Continuous validation maps (e.g. SDM suitability) counted only cells
    equal to 1 as presences, so they were evaluated as all absent,
    without warning. New argument `threshold` (default 0.5): validation
    cells \>= `threshold` are presences, for binary and continuous maps
    alike (0/1 maps unchanged); values outside \[0, 1\] stop with a
    message.
  - File names were matched as substrings (`"Plantago_alpina"` also
    matched `"Plantago_alpina_minor.tif"`, giving a cryptic error); they
    are now matched exactly.
  - Empty (`NA`) cells of the validation data are not evaluated, so
    presence-only validation data need a `mask` to define absences.
    Without absences, Spec and TSS are `NaN`, now with a warning per
    species.
  - Packaged example data: the tiger validation map
    (`inst/extdata/SDM/Panthera_tigris.tif`) was presence-only (1/`NA`),
    unlike the 11 other species (0/1); its earlier TSS came only from
    the misaligned mask. It is now 0/1 on land and `NA` at sea: a 1°
    cell whose centre lies at sea (outside `world_countries.shp`) is not
    evaluated, whatever its value; other land cells are 1 where the
    tiger is present and 0 elsewhere in the map’s extent.
  - A validation map in another coordinate system was cropped to the
    range map’s extent when projected, so validation presences beyond it
    were lost (made-up case: Sen 1.00 instead of 0.25). It is now
    projected whole onto the range map’s grid (the 12 packaged species
    give the same results).
  - `valData_type = "SHP"` with a `mask` stopped; the shapefile is now
    rasterized on the mask grid.
  - Names: the `"range_speciesKey_<key>_"` prefix of
    `species_csvs_to_ranges(range_save_as = "tif")` files is ignored,
    and `"_"` and spaces count as the same (`"Genus species"` in
    shapefiles matches `"Genus_species.tif"`); still exact otherwise.
    Two files giving the same name, no validation data, or no name in
    common stop with a clear message (it was “arguments imply differing
    number of rows”).
  - With a `mask`, `NA` cells of continuous validation maps were
    absences while those of 0/1 maps were not evaluated: now none are
    evaluated, except in presence-only maps, where `NA` inside the mask
    is an absence.
  - `print_map = TRUE` writes the maps also with `verbose = FALSE`, and
    shapefiles are read quietly then; the match message counts the
    validation species (“x% (n of m) of the validation species have a
    range map”).

## gbif.range 1.9.2

CRAN release: 2026-09-03

- Updated Readme & Description
- Compatibility with new rgbif R package v3.9

## gbif.range 1.9.1

CRAN release: 2026-08-07

- CRAN compliance v3

## gbif.range 1.9.0

- Added
  [`merge_range()`](https://8ginette8.github.io/gbif.range/reference/merge_range.md)
- Improved speed of
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
- Corrected cluster convergence bug in
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
- Corrected column error when get_status set with `level = "all"`
- CRAN compliance v2
- Corrected documentation
- Added
  [`gbif_have()`](https://8ginette8.github.io/gbif.range/reference/gbif_have.md)
  helper for example run

## gbif.range 1.8.0

- Move manuscript plots in a dedicated vignette
- Updated the examples and vignettes
- Lower the size and time length of the examples
- Debugging
- Documentation updated
- CRAN compliance v1

## gbif.range 1.7.1

- Updated documentation

## gbif.range 1.7.0

- Updated documentation
- Updated package framework
- Package structure and verbose updated

## gbif.range 1.6.3

- Added pkgdown website
- Added Part 0 vignette “Getting Started” with pre-computed figures
- Updated all vignettes with pre-computed figures
- Updated `README.md`
- Updated parameters in
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  and
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)

## gbif.range 1.6.2

- Updated examples and documentation
- Updated vignettes
- Updated
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)
- Corrected example issues and code incompatibility

## gbif.range 1.6.1

- Updated
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md):
  new `level` parameter
- Minor naming fix
- Updated
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md):
  new progress bars

## gbif.range 1.6.0

- Added disk-based batch workflow for large multi-species GBIF exports:
  [`split_gbif_by_species()`](https://8ginette8.github.io/gbif.range/reference/split_gbif_by_species.md),
  [`species_csvs_to_ranges()`](https://8ginette8.github.io/gbif.range/reference/species_csvs_to_ranges.md),
  [`read_range_rds()`](https://8ginette8.github.io/gbif.range/reference/read_range_rds.md)
- Added `Collate` field to `DESCRIPTION` for explicit R file load
  ordering
- Added three focused workflow vignettes
- Updated `README.md` with Vignettes section

## gbif.range 1.5.3

- Improved documentation of package and
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)
- Updated
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  with new backend support (`occ_download` parameters)

## gbif.range 1.5.2

- Added `area_data`: bundled dataset of `gbif.range`- vs. IUCN-derived
  range area estimates, added alongside new examples mirroring the draft
  paper plots.
- Updated test routine
- Updated
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)

## gbif.range 1.5.1

- Clarified taxonomic harmonization in
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  documentation
- Updated `gbif.range` Rd

## gbif.range 1.5.0

- Polished documentation and CI
- Updated evaluation functions and examples
- Added
  [`get_gbif_count()`](https://8ginette8.github.io/gbif.range/reference/get_gbif_count.md):
  estimate record volume before downloading
- Changing functions name to:
  [`make_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/make_ecoreg.md),
  [`get_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/get_ecoreg.md),
  [`check_and_get_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/check_and_get_ecoreg.md)

## gbif.range 1.4.7

- Added package-level help page
- Updated
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
- Used `&&` in GBIF status checks
- Updated `.gitignore` and `README.md`

## gbif.range 1.4.0

- Added
  [`evaluate_range()`](https://8ginette8.github.io/gbif.range/reference/evaluate_range.md):
  validate range maps against independent distribution data (SDMs, IUCN
  polygons) with precision, sensitivity, specificity, and TSS
- Added
  [`cv_range()`](https://8ginette8.github.io/gbif.range/reference/cv_range.md):
  cross-validate a
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  output against its own occurrence data using spatial or random folds
- Added
  [`make_blocks()`](https://8ginette8.github.io/gbif.range/reference/make_blocks.md):
  split observations into balanced random or spatially structured folds
  for cross-validation workflows
- Added `area_data`: bundled dataset of `gbif.range`- vs. IUCN-derived
  range area estimates for validation examples
- Added internal helper functions (`helpers.R`) for argument checking
  and shared utilities across functions
- Introduced formal R5 reference classes `getRange` and `getGBIF`
  (`classes.R`) to store function outputs with their original arguments
- Added `check_and_get_bioreg()` and `get_bioreg()` as helpers for
  ecoregion download and caching

## gbif.range 1.1.0

- Added `make_ecoregion()`: build custom ecoregion layers from
  environmental rasters via k-means clustering
- Moved dependencies from `Depends` to `Imports` for cleaner namespace
  handling.
- Added `sf` and `cluster` as dependencies
- Expanded
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
  with additional ecoregion flexibility and resolution control via the
  `res` argument

## gbif.range 1.0.0

- First stable release under the name `gbif.range` on GitHub
- Full migration from `raster` to `terra` (SpatRaster/SpatVector
  compatibility)
- Renamed `get_taxonomy()` to
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md):
  added IUCN Red List status retrieval and infra-specific taxa
  (subspecies, varieties) lookup
- Improved
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  synonym handling and tiling robustness
- Added
  [`read_ecoreg()`](https://8ginette8.github.io/gbif.range/reference/read_ecoreg.md)
  and `ecoreg_list` for bundled ecoregion management

## gbif.range 0.2.0

- Renamed package from `wsl.gbif` to `gbif.range`
- Same for function containing ‘wsl’: `wsl_doi()` to
  [`get_doi()`](https://8ginette8.github.io/gbif.range/reference/get_doi.md),
  `wsl_gbif()` to
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md),
  `wsl_obs_filter()` to
  [`obs_filter()`](https://8ginette8.github.io/gbif.range/reference/obs_filter.md)
- Added
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md):
  ecoregion-constrained species range inference
- Added `conv_function()`: internal polygon builder used by
  [`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
- Added `get_taxonomy()` (later renamed
  [`get_status()`](https://8ginette8.github.io/gbif.range/reference/get_status.md)):
  GBIF backbone taxonomy inspection including accepted names and
  synonyms
- Expanded
  [`get_gbif()`](https://8ginette8.github.io/gbif.range/reference/get_gbif.md)
  with dynamic moving-window tiling for \> 100,000 records and improved
  synonym-aware downloads
- Added `ClusterR`, `FNN`, `geometry`, `mclust`, and `rgeos` as
  dependencies
