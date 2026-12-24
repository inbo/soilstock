# Creates data/soil_example.rda from the raw example file.
# Run from the package root after changing the raw file:
# Run this script from the package root to update the data.

soil_example <- readRDS(file.path("data-raw", "soil_example.rds"))

usethis::use_data(soil_example, overwrite = TRUE, compress = "xz")
