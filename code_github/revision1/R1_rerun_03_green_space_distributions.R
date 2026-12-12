rm(list = ls())

# 03_prep_greenspace.R (figure section)
# Purpose: Figures S2b and S2c (tract-level NDVI and distance-to-nearest-green-space
#          distributions, LA and NYC) from the saved Step 3 outputs, with the Step 3
#          plotting code. Step 3 data are not changed in revision 1.

project.folder <- paste0(print(here::here()), "/")
source(paste0(project.folder, "code_github/init_directory_structure.R"))
source(paste0(functions.folder, "script_initiate.R"))

# Revision 1 run: Step 3 outputs are read from data/generated/; figures are
# written to output/revision1/.
output.folder <- paste0(output.folder, "revision1/")

library(ggplot2)
library(dplyr)

dta_nyc_green_spaces    <- readRDS(paste0(generated.data.folder, "ndvi_nyc_census_tract.rds"))
dta_la_green_spaces     <- readRDS(paste0(generated.data.folder, "ndvi_la_census_tract.rds"))
cs_access_euclidean_nyc <- readRDS(paste0(generated.data.folder, "cs_access_euclidean_nyc.rds"))
cs_access_euclidean_la  <- readRDS(paste0(generated.data.folder, "cs_access_euclidean_la.rds"))

cs_access_euclidean_la$city  <- "Los Angeles"
cs_access_euclidean_nyc$city <- "New York City"

# Check: one row per tract and every NDVI tract has a distance row
for (p in list(list(dta_nyc_green_spaces, cs_access_euclidean_nyc),
               list(dta_la_green_spaces,  cs_access_euclidean_la))) {
  stopifnot(!anyDuplicated(p[[1]]$GEOID), !anyDuplicated(p[[2]]$GEOID),
            setequal(p[[1]]$GEOID, p[[2]]$GEOID))
}

dt_nyc <- dplyr::left_join(dta_nyc_green_spaces, cs_access_euclidean_nyc, by = "GEOID")
dt_la  <- dplyr::left_join(dta_la_green_spaces,  cs_access_euclidean_la,  by = "GEOID")
dt <- rbind(dt_nyc, dt_la)
stopifnot(nrow(dt) == nrow(dta_nyc_green_spaces) + nrow(dta_la_green_spaces))

green_palette <- c(
  "Los Angeles"  = "#009E73",  # bluish-green
  "New York City" = "#0072B2"   # blue
)

png(paste0(output.folder, "green_space_ndvi_distribution.png"), 900, 460)
print(ggplot(dt, aes(x = NDVI, fill = city)) +
  geom_density(alpha = 0.5) +
  scale_fill_manual(values = green_palette) +
  labs(
    title = "NDVI Distribution",
    x = "NDVI (0–1)", y = "Density", fill = "City"
  ) +
  theme_bw(base_size = 13))
dev.off()

png(paste0(output.folder, "green_space_distance_distribution.png"), 900, 460)
print(ggplot(dt, aes(x =closest_greenspace, fill = city)) +
  geom_density(alpha = 0.5) +
  scale_fill_manual(values = green_palette) +
  labs(
    title = "Distance to Nearest Green Space Distribution",
    x = "Distance to closest greenspace (m)", y = "Density", fill = "City"
  ) +
  coord_cartesian(xlim = c(0, 5000)) +
  theme_bw(base_size = 13))
dev.off()

print(dt |> group_by(city) |> summarise(n = n(), n_ndvi = sum(!is.na(NDVI)),
                                         n_distance = sum(!is.na(closest_greenspace))))
