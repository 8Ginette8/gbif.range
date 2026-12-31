\donttest{
# Load available ecoregions
eco_terra <- read_ecoreg(
    ecoreg_name = "eco_terra",
    save_dir = tempdir(),
    format = "sf"
)

# First download the worldwide observations of the panda from GBIF
obs_am <- get_gbif(sp_name = "Ailuropoda melanoleuca")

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
}
