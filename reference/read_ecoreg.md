# Read an Ecoregion Layer

Load one of the packaged ecoregion datasets listed in
[`ecoreg_list()`](https://8ginette8.github.io/gbif.range/reference/ecoreg_list.md).
If the requested data are not available locally, they are downloaded
first.

## Usage

``` r
read_ecoreg(ecoreg_name = "eco_terra", save_dir = NULL, format = "SpatVector")
```

## Arguments

- ecoreg_name:

  Character. File name of the ecoregion dataset to load. See
  `ecoreg_list` for available options.

- save_dir:

  Character. Directory where the downloaded files are stored. Defaults
  to [`tempdir()`](https://rdrr.io/r/base/tempfile.html) unless the
  `gbif.range.save_dir` option or `GBIF_RANGE_SAVE_DIR` environment
  variable is set, in which case that location is used instead.

- format:

  `"SpatVector"` (default) or `"sf"`.

## Value

An ecoregion layer as a `SpatVector` or `sf` object, depending on
`format`; for `eco_hd_marine`, with the coast-clipped polygons in
`attr(x, "coast_clipped")` (see Details).

## Details

Four datasets are currently available:

\(1\) `eco_terra` for terrestrial species, based on The Nature
Conservancy version adapted from Olson et al. (2001). Levels
(`ecoreg_name` in
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)):
`"ECO_NAME"`, `"WWF_MHTNAM"`, `"WWF_REALM2"`.

\(2\) `eco_marine` for coastal marine species (no open ocean), based on
Spalding et al. (2007, 2012). Levels: `"ECOREGION"`, `"PROVINCE"`,
`"REALM"`.

\(3\) `eco_hd_marine` (recommended for marine species): marine
ecoregions (Spalding et al. 2007) plus pelagic provinces (Spalding et
al. 2012), so it covers the open ocean. Levels: `"ECOREGION"`,
`"PROVINC"`, `"REALM"`. `"ECOREGION"` is empty for the 37 pelagic
provinces (`TYPE = "PPOW"`): with `ecoreg_name = "ECOREGION"`,
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
keeps their records and names each one `"unnamed_<row>"` (use
`"PROVINC"` for named open-ocean provinces). The archive holds two
versions, and `read_ecoreg()` provides both: it returns the polygons
that are not clipped to the coast (coastal ecoregions extend over land,
so records on the shore fall inside), with the coast-clipped polygons
attached as `attr(x, "coast_clipped")`.
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
builds the range on the first and cuts the final range with the second,
so the range holds no land. In a test on 160 marine species (IUCN maps,
balanced), this kept nearly all records (0.2% outside vs 15% with the
coast-clipped polygons alone) and raised TSS from 0.36 to 0.41.

`eco_marine` (coastal ecoregions only, no open ocean) remains available;
its polygons extend over land and ranges built on it are not cut to the
sea.

\(4\) `eco_fresh` for freshwater species, based on Abell et al. (2008).
Level: `"ECOREGION"`.

Layers are returned as published, without repairing invalid geometries;
[`get_range()`](https://8ginette8.github.io/gbif.range/reference/get_range.md)
repairs only the ecoregions it uses.

## References

Olson, D. M., Dinerstein, E., Wikramanayake, E. D., Burgess, N. D.,
Powell, G. V. N., Underwood, E. C., D'Amico, J. A., Itoua, I., Strand,
H. E., Morrison, J. C., Loucks, C. J., Allnutt, T. F., Ricketts, T. H.,
Kura, Y., Lamoreux, J. F., Wettengel, W. W., Hedao, P., Kassem, K. R.
2001. Terrestrial ecoregions of the world: a new map of life on Earth.
BioScience 51(11):933-938.
[doi:10.1641/0006-3568(2001)051\[0933:TEOTWA\]2.0.CO;2](https://doi.org/10.1641/0006-3568%282001%29051%5B0933%3ATEOTWA%5D2.0.CO%3B2)

The Nature Conservancy (2009). Global Ecoregions, Major Habitat Types,
Biogeographical Realms and The Nature Conservancy Terrestrial Assessment
Units. GIS layers developed by The Nature Conservancy with multiple
partners, combined from Olson et al. (2001), Bailey 1995 and Wiken 1986.
Cambridge (UK): The Nature Conservancy.

Spalding, M. D., Fox, H. E., Allen, G. R., Davidson, N., Ferdaña, Z. A.,
Finlayson, M., Halpern, B. S., Jorge, M. A., Lombana, A., Lourie, S. A.,
Martin, K. D., McManus, E., Molnar, J., Recchia, C. A., Robertson, J.
(2007). Marine Ecoregions of the World: A Bioregionalization of Coastal
and Shelf Areas. BioScience, 57(7), 573-583.
[doi:10.1641/B570707](https://doi.org/10.1641/B570707)

Spalding, M. D., Agostini, V. N., Rice, J., & Grant, S. M. (2012).
Pelagic provinces of the world: a biogeographic classification of the
world's surface pelagic waters. Ocean & Coastal Management, 60, 19-30.
[doi:10.1016/j.ocecoaman.2011.12.016](https://doi.org/10.1016/j.ocecoaman.2011.12.016)

The Nature Conservancy (2012). Marine Ecoregions and Pelagic Provinces
of the World. GIS layers developed by The Nature Conservancy with
multiple partners, combined from Spalding et al. (2007) and Spalding et
al. (2012). Cambridge (UK): The Nature Conservancy.

Abell, R., Thieme, M. L., Revenga, C., Bryer, M., Kottelat, M.,
Bogutskaya, N., Coad, B., Mandrak, N., Contreras Balderas, S., Bussing,
W., Stiassny, M. L. J., Skelton, P., Allen, G. R., Unmack, P., Naseka,
A., Ng, R., Sindorf, N., Robertson, J., Armijo, E., Higgins, J. V.,
Heibel, T. J., Wikramanayake, E., Olson, D., Lopez, H. L., Reis, R. E.,
Lundberg, J. G., Sabaj Perez, M. H., Petry, P. (2008). Freshwater
Ecoregions of the World: A New Map of Biogeographic Units for Freshwater
Biodiversity Conservation. BioScience, 58(5), 403-414.
[doi:10.1641/B580507](https://doi.org/10.1641/B580507)

## See also

[`ecoreg_list`](https://8ginette8.github.io/gbif.range/reference/ecoreg_list.md)
for the list of available datasets,
[`get_ecoreg`](https://8ginette8.github.io/gbif.range/reference/get_ecoreg.md)()
to force a fresh download, and
[`check_and_get_ecoreg`](https://8ginette8.github.io/gbif.range/reference/check_and_get_ecoreg.md)()
for the underlying download check.

## Examples

``` r
# \donttest{
shp_eco_terra <- read_ecoreg("eco_terra", save_dir = tempdir())
terra::plot(shp_eco_terra)

# }
```
