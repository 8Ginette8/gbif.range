\donttest{
# Load available ecoregions
eco_terra <- read_ecoreg(ecoreg_name = "eco_terra", save_dir = tempdir())

# Worldwide observations of the giant panda from GBIF
obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")

# Guard against an unavailable remote source
if (gbif_have(eco_terra, obs_am)) {

# Undated records are kept by get_gbif() by default; for the panda they are
# doubtful (old or misplaced), so leave them out here
obs_am <- obs_am[!is.na(obs_am$year), ]

# Range map: one polygon per occupied ecoregion
rng <- get_range(occ_coord = obs_am, ecoreg = eco_terra,
                 ecoreg_name = "ECO_NAME")
print(nrow(rng$rangeOutput))
print(sum(terra::expanse(rng$rangeOutput, unit = "km")))

# Dissolve into a single polygon. The area is unchanged, which shows the
# ecoregion polygons did not overlap.
merged <- merge_range(rng)
print(nrow(merged))
print(sum(terra::expanse(merged, unit = "km")))

}
}
