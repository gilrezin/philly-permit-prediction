# =====================================================================
# Transit + walking travel time to Center City Philadelphia
# Isochrone gradient map built with r5r
#
# Center City is treated as a "super sink": every grid cell inside it is
# a destination, and each origin's travel time is the time to whichever
# Center City cell it can reach fastest.
#
# Run from assignments/final_project/. The first run clips the statewide
# OSM file to Philadelphia, downloads SEPTA GTFS and builds the R5
# network (about 5 minutes); later runs reuse all of that.
# =====================================================================

# ---- 0. Setup --------------------------------------------------------
options(java.parameters = "-Xmx4G")   # must be set before r5r loads
options(tigris_use_cache = TRUE)
rJavaEnv::use_java(21)                # R5 needs Java 21

library(r5r)
library(sf)
library(dplyr)
library(ggplot2)
library(tigris)
library(data.table)

# Parameters you may want to change
cell_size_m       <- 250     # hexagon width (metres); smaller = finer + slower
depart_time       <- "07:30:00"  # start of the departure window (local time)
time_window_min   <- 60      # travel times are the median over this window
max_walk_min      <- 30      # max total walking for access/egress/transfers
max_trip_min      <- 120     # trips longer than this are "unreachable"
colour_cap_min    <- 90      # top of the colour scale
iso_breaks        <- c(15, 30, 45, 60)  # isochrone contour lines (minutes)
osm_buffer_m      <- 5000    # street network extends this far past the city

# Statewide OSM extract (Geofabrik). R5 can't use it directly - it is too
# big - so section 2 clips it to Philadelphia.
osm_state <- file.path("data", "r5", "pennsylvania-latest.osm.pbf")

# R5 reads every .pbf and .zip in its folder, so the clipped network gets
# a folder of its own
r5_dir  <- file.path("data", "r5", "philadelphia")
raw_dir <- file.path("data", "raw")
dir.create(r5_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Geography: city, Center City, hex grid -----------------------
crs_m <- 26918   # UTM 18N, metres

tracts <- tracts(state = "PA", county = "Philadelphia", cb = TRUE,
                 year = 2023, progress_bar = FALSE) |>
  st_transform(crs_m)

city <- st_union(tracts)

# Center City = census tracts 1 through 12 (Vine St to South St,
# Schuylkill River to Delaware River)
center_city <- tracts |>
  filter(as.numeric(NAME) < 13) |>
  st_union()

# Hexagons covering the city; each hex centroid is a routing origin
hexes <- st_make_grid(city, cellsize = cell_size_m, square = FALSE) |>
  st_as_sf() |>
  rename(geometry = x)
centroids <- st_centroid(hexes$geometry)
keep      <- lengths(st_within(centroids, city)) > 0
hexes     <- hexes[keep, ]
centroids <- centroids[keep]
hexes$id  <- as.character(seq_len(nrow(hexes)))
hexes$in_center_city <- lengths(st_within(centroids, center_city)) > 0

pts <- st_coordinates(st_transform(centroids, 4326))
points <- data.frame(id = hexes$id, lon = pts[, 1], lat = pts[, 2])

origins      <- points
destinations <- points[hexes$in_center_city, ]
message(nrow(origins), " origins, ", nrow(destinations),
        " Center City destinations")

# ---- 2. Data: street network + transit schedules ---------------------
options(timeout = 1800)

# 2a. Clip the Pennsylvania OSM file to the city plus a buffer, using the
#     OSM library that ships inside the R5 jar (no osmium needed)
osm_city <- file.path(r5_dir, "philadelphia.osm.pbf")
if (!file.exists(osm_city)) {
  if (!file.exists(osm_state)) {
    download.file(
      "https://download.geofabrik.de/north-america/us/pennsylvania-latest.osm.pbf",
      osm_state, mode = "wb"
    )
  }
  r5_jar <- list.files(tools::R_user_dir("r5r", "cache"), "^r5-.*\\.jar$",
                       recursive = TRUE, full.names = TRUE)
  if (length(r5_jar) == 0) stop("R5 jar not found - run r5r::download_r5() first.")
  rJava::.jinit(classpath = r5_jar[1])

  bb <- st_bbox(st_transform(st_buffer(city, osm_buffer_m), 4326))

  message("Clipping ", basename(osm_state), " to Philadelphia (about 2 minutes)...")
  osm_db  <- tempfile("osm_clip_db")            # temporary on-disk index
  osm_tmp <- file.path(raw_dir, "clip_in_progress.osm.pbf")
  osm <- rJava::.jnew("com/conveyal/osmlib/OSM", osm_db)
  rJava::.jfield(osm, "tileIndexing") <- TRUE
  osm$readFromFile(normalizePath(osm_state))

  clip <- rJava::.jnew("com/conveyal/osmlib/TileOSMSource", osm)
  clip$setBoundingBox(bb[["ymin"]], bb[["xmin"]], bb[["ymax"]], bb[["xmax"]])
  out_stream <- rJava::.jnew("java/io/FileOutputStream", osm_tmp)
  pbf_writer <- rJava::.jnew("com/conveyal/osmlib/PBFOutput",
                             rJava::.jcast(out_stream, "java/io/OutputStream"))
  clip$copyTo(rJava::.jcast(pbf_writer, "com/conveyal/osmlib/OSMEntitySink"))
  out_stream$close()
  osm$close()
  unlink(paste0(osm_db, c("", ".p")))
  file.rename(osm_tmp, osm_city)   # only appears in r5_dir once complete
}

# 2b. SEPTA GTFS: one zip that holds a bus feed (bus, trolley, subway/El)
#     and a Regional Rail feed
septa_bus  <- file.path(r5_dir, "septa_bus.zip")
septa_rail <- file.path(r5_dir, "septa_rail.zip")
if (!file.exists(septa_bus) || !file.exists(septa_rail)) {
  septa_zip <- file.path(raw_dir, "septa_gtfs_public.zip")
  if (!file.exists(septa_zip)) {
    download.file(
      "https://github.com/septadev/GTFS/releases/latest/download/gtfs_public.zip",
      septa_zip, mode = "wb"
    )
  }
  unzip(septa_zip, exdir = raw_dir)
  file.rename(file.path(raw_dir, "google_bus.zip"),  septa_bus)
  file.rename(file.path(raw_dir, "google_rail.zip"), septa_rail)
}

# 2c. Pick a departure date the schedules actually cover: the Tuesday
#     closest to the middle of the period where both feeds are valid
feed_range <- function(zip) {
  tmp <- tempfile()
  cal <- fread(unzip(zip, "calendar.txt", exdir = tmp))
  as.Date(as.character(c(min(cal$start_date), max(cal$end_date))), "%Y%m%d")
}
ranges     <- lapply(c(septa_bus, septa_rail), feed_range)
valid_from <- max(do.call(c, lapply(ranges, `[`, 1)))
valid_to   <- min(do.call(c, lapply(ranges, `[`, 2)))
days       <- seq(valid_from, valid_to, by = "day")
tuesdays   <- days[format(days, "%u") == "2"]
depart_date <- tuesdays[which.min(abs(tuesdays - (valid_from + (valid_to - valid_from) / 2)))]
departure_datetime <- as.POSIXct(paste(depart_date, depart_time),
                                 tz = "America/New_York")
message("Feeds valid ", valid_from, " to ", valid_to,
        "; routing for ", format(departure_datetime, "%A %Y-%m-%d %H:%M"))

# ---- 3. Routing ------------------------------------------------------
r5r_network <- build_network(data_path = r5_dir, verbose = FALSE)

ttm <- travel_time_matrix(
  r5r_network,
  origins            = origins,
  destinations       = destinations,
  mode               = c("WALK", "TRANSIT"),
  departure_datetime = departure_datetime,
  time_window        = time_window_min,
  percentiles        = 50,
  max_walk_time      = max_walk_min,
  max_trip_duration  = max_trip_min,
  progress           = TRUE
)

stop_r5(r5r_network)
rJava::.jgc(R.gc = TRUE)

# Super sink: keep the fastest Center City destination for each origin
to_cc <- as.data.table(ttm)[, .(minutes = min(travel_time_p50)), by = .(id = from_id)]

hexes <- left_join(hexes, to_cc, by = "id")
st_write(hexes, file.path("data", "center_city_travel_time.gpkg"),
         delete_dsn = TRUE, quiet = TRUE)

# ---- 4. Map ----------------------------------------------------------
# Isochrone lines: outline of everything reachable within each break
isochrones <- lapply(iso_breaks, function(b) {
  st_sf(minutes = b,
        geometry = st_union(hexes$geometry[!is.na(hexes$minutes) & hexes$minutes <= b]))
}) |>
  bind_rows() |>
  st_cast("MULTILINESTRING")

p <- ggplot() +
  geom_sf(data = city, fill = "grey85", colour = NA) +
  geom_sf(data = hexes, aes(fill = minutes, colour = minutes), linewidth = 0.1) +
  geom_sf(data = isochrones, colour = "white", linewidth = 0.25, alpha = 0.8) +
  geom_sf(data = center_city, fill = NA, colour = "black", linewidth = 0.6) +
  geom_sf(data = city, fill = NA, colour = "grey30", linewidth = 0.3) +
  scale_fill_viridis_c(
    option = "magma", direction = -1,
    limits = c(0, colour_cap_min), oob = scales::squish,
    breaks = seq(0, colour_cap_min, 15),
    labels = function(x) ifelse(x == colour_cap_min, paste0(x, "+"), x),
    na.value = "grey85", name = "Minutes",
    aesthetics = c("fill", "colour"),
    guide = guide_colourbar(barheight = unit(60, "mm"), barwidth = unit(4, "mm"))
  ) +
  labs(
    title    = "Travel time to Center City by transit and walking",
    subtitle = paste0(
      "Median door-to-door time to the nearest point in Center City (black outline),\n",
      "departing ", format(departure_datetime, "%A %B %e, %Y"), " between ",
      format(departure_datetime, "%H:%M"), " and ",
      format(departure_datetime + time_window_min * 60, "%H:%M"),
      ". White lines: ", paste(iso_breaks, collapse = ", "), " min."
    ),
    caption  = paste0(
      "Grey: not reachable within ", max_trip_min, " min or no street access. ",
      "Routing: r5r. Data: SEPTA GTFS, OpenStreetMap."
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

ggsave("outputs/isochrone_center_city.png", p, width = 8, height = 9, dpi = 300)
p
