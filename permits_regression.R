# =====================================================================
# OLS: travel time to Center City vs. building permits, by block group
#
# Uses the hex-level travel times written by isochrone_center_city.R
# (data/center_city_travel_time.gpkg) and permits.csv. Both are
# aggregated to Census block groups, a linear model is fitted, and the
# residuals are mapped.
#
# Run from assignments/final_project/.
# =====================================================================

# ---- 0. Setup --------------------------------------------------------
options(tigris_use_cache = TRUE)

library(sf)
library(dplyr)
library(ggplot2)
library(tigris)
library(data.table)

# Permit types to count (matched against the `typeofwork` column).
# Run sort(unique(permits$typeofwork)) after section 1 to see every option.
permit_types <- c("New Construction", "New Construction or Additions")

# Model to fit. Available block-group variables:
#   minutes  mean transit + walking time to Center City
#   permits  number of permits of the types above
# Swap the two sides to predict permits from travel time instead.
model_formula <- permits ~ minutes

crs_m <- 26918   # UTM 18N, metres (same as the travel time grid)

# ---- 1. Inputs -------------------------------------------------------
hexes <- st_read(file.path("data", "center_city_travel_time.gpkg"), quiet = TRUE)

permits <- fread("permits.csv",
                 select = c("permitnumber", "typeofwork", "lat", "lng"))

block_groups <- block_groups(state = "PA", county = "Philadelphia", cb = TRUE,
                             year = 2023, progress_bar = FALSE) |>
  st_transform(crs_m) |>
  select(GEOID)

# ---- 2. Aggregate to block groups ------------------------------------
# Travel time: mean of every hexagon that overlaps the block group
# (hexagons with no route are ignored)
overlaps <- st_intersects(block_groups, hexes)
block_groups$minutes <- vapply(
  overlaps,
  function(i) mean(hexes$minutes[i], na.rm = TRUE),
  numeric(1)
)
block_groups$minutes[is.nan(block_groups$minutes)] <- NA

# Permits: count of selected types whose point falls inside the block group
missing_types <- setdiff(permit_types, unique(permits$typeofwork))
if (length(missing_types) > 0) {
  warning("Not found in typeofwork: ", paste(missing_types, collapse = ", "))
}

selected <- permits[typeofwork %in% permit_types & !is.na(lat) & !is.na(lng)]
#selected <- permits[!is.na(lat) & !is.na(lng)]
selected_sf <- st_as_sf(selected, coords = c("lng", "lat"), crs = 4326) |>
  st_transform(crs_m)

block_groups$permits <- lengths(st_intersects(block_groups, selected_sf))

message(nrow(selected), " permits of type: ", paste(permit_types, collapse = "; "))
message(sum(block_groups$permits), " fall inside a block group; ",
        sum(is.na(block_groups$minutes)), " of ", nrow(block_groups),
        " block groups have no travel time and are left out of the model")

# ---- 3. OLS ----------------------------------------------------------
model_data <- block_groups |> filter(!is.na(minutes))

fit <- lm(model_formula, data = st_drop_geometry(model_data))
print(summary(fit))

model_data$fitted   <- fitted(fit)
model_data$residual <- resid(fit)

st_write(model_data, file.path("data", "permits_regression_residuals.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)

# ---- 4. Residual map -------------------------------------------------
response <- all.vars(model_formula)[1]
units    <- c(minutes = "minutes", permits = "permits")[[response]]

# Symmetric colour scale around zero; the most extreme 2% share the end colours
lim <- unname(quantile(abs(model_data$residual), 0.98))
city <- st_union(block_groups)

p <- ggplot() +
  geom_sf(data = city, fill = "grey85", colour = NA) +
  geom_sf(data = model_data, aes(fill = residual), colour = "white", linewidth = 0.05) +
  geom_sf(data = city, fill = NA, colour = "grey30", linewidth = 0.3) +
  scale_fill_distiller(
    palette = "RdBu", direction = -1,
    limits = c(-lim, lim), oob = scales::squish,
    name = paste0("Residual\n(", units, ")"),
    guide = guide_colourbar(barheight = unit(60, "mm"), barwidth = unit(4, "mm"))
  ) +
  labs(
    title    = paste0("OLS residuals: ", deparse(model_formula)),
    subtitle = paste0(
      "Observed minus predicted, by Census block group. Red = higher than the model predicts,\n",
      "blue = lower. Permits counted: ", paste(permit_types, collapse = "; "), "."
    ),
    caption  = paste0(
      "n = ", nobs(fit), " block groups, R² = ",
      formatC(summary(fit)$r.squared, format = "f", digits = 3),
      ". Grey: no travel time. Colour scale capped at ±", round(lim), " ", units, "."
    )
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 14),
    plot.subtitle   = element_text(colour = "grey25", lineheight = 1.1),
    plot.caption    = element_text(colour = "grey40", hjust = 0),
    plot.margin     = margin(10, 10, 10, 10),
    plot.background = element_rect(fill = "white", colour = NA)
  )

ggsave("outputs/permits_regression_residuals.png", p, width = 8, height = 9, dpi = 300)

