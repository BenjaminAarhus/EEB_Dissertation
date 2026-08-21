# libraries ---------------------------------------------------------------

library(here)
library(tidyverse)
library(adehabitatHR)
library(amt)
library(sf)
library(ggplot2)

# data --------------------------------------------------------------------

data <- read_csv("data/combined_full_herpes.csv")  |> 
  filter(str_detect(tag, "^041F|^1A0"))

# Remove null x and Y coords

data <- data |>
  filter(!is.na(x), !is.na(y), !is.na(age), !is.na(sex), !is.na(repro), !is.na(herpes_status), !is.na(ticks))

# check we've got the right dates and grid --------------------------------

data |>
  ungroup() |>
  # group_by() call here is to check we don't have multiple grids
  group_by(grid) |>
  summarise(
    min_date = min(date),
    max_date = max(date)
  )
# select the grid
data_grid_3 <- data[data$grid == 3,]

# number of locations seen  -----------------------------------------------

n_locs <-
  data_grid_3 |>
  mutate(x_y = paste0(x, "-", y)) |>
  group_by(tag) |>
  dplyr::summarise(number_of_different_locations_seen = length(unique(x_y))) 

# number of hits on the logger --------------------------------------------

n_times <-
  data_grid_3 |>
  group_by(tag) |>
  summarise(number_of_times_seen = n()) 

# amt polygons ------------------------------------------------------------

# Create polygons for multiple observations
polygons <- 
  data_grid_3 |>
  group_by(tag) %>%
  left_join(n_locs) |>
  filter(number_of_different_locations_seen >= 2) |>
  reframe(
    x = c(x, x[1]),
    y = c(y, y[1])
  ) %>%
  ungroup() |>
  group_by(tag) %>%
  reframe(
    geometry = st_sfc(st_polygon(list(cbind(x, y))))
  ) %>%
  st_as_sf() |>
  st_convex_hull()

# Create small circular buffers for single observations
single_points <- 
  data_grid_3 |>
  group_by(tag) %>%
  left_join(n_locs) |>
  filter(number_of_different_locations_seen == 1) |>
  summarise(
    geometry = st_sfc(st_point(c(mean(x), mean(y))))
  ) %>%
  st_as_sf() |>
  st_buffer(dist = 0.1)  # Adjust the buffer size as needed

# Combine polygons and buffered points
all_polygons <- rbind(polygons, single_points)

# ---- total loggers per polygon -------------------------------------------

# Build unique logger locations from the per-hit data for this grid
logger_pts <- data_grid_3 %>%
  dplyr::filter(!is.na(logger_id), !is.na(x), !is.na(y)) %>%
  dplyr::distinct(logger_id, x, y)

# Make an sf points layer for the loggers
logger_pts_sf <- sf::st_as_sf(logger_pts, coords = c("x", "y"),
                              crs = sf::st_crs(all_polygons))  # align CRS

# For each polygon, count how many distinct loggers fall inside
# (we used distinct logger_id above, so simple length of the intersection index is fine)
poly_to_loggers_idx <- sf::st_intersects(all_polygons, logger_pts_sf)

hr_total_loggers_df <- tibble::tibble(
  tag = all_polygons$tag,
  hr_total_loggers = lengths(poly_to_loggers_idx)
)

# Perform intersection analysis

dt_col <- intersect(names(data_grid_3), c("date"))[1]
if (is.na(dt_col)) stop("Could not find a datetime column in the per-hit table to derive windows.")
tag_windows <- data_grid_3 %>%
  transmute(tag, dt = !!rlang::sym(dt_col)) %>%
  mutate(dt = as.POSIXct(dt, tz = "UTC")) %>%
  filter(!is.na(tag), !is.na(dt)) %>%
  group_by(tag) %>%
  summarise(window_start = min(dt), window_end = max(dt), .groups = "drop")


intersections <- st_intersects(all_polygons)
tags <- all_polygons$tag
intersections_df <- map2_df(
  .x = seq_along(intersections),
  .y = intersections,
  .f = function(i, intersect_indices) {
    tibble(
      tag1 = tags[i],
      tag2 = tags[intersect_indices]
    )
  }
)

tw1 <- tag_windows %>%
  rename(window_start_1 = window_start, window_end_1 = window_end, tag1 = tag)

tw2 <- tag_windows %>%
  rename(window_start_2 = window_start, window_end_2 = window_end, tag2 = tag)

intersections_df <- intersections_df %>%
  # attach windows for both tags
  left_join(tw1, by = "tag1") %>%
  left_join(tw2, by = "tag2") %>%
  # keep only rows with both windows known
  filter(!is.na(window_start_1), !is.na(window_end_1),
         !is.na(window_start_2), !is.na(window_end_2)) %>%
  # temporal overlap test: max(starts) <= min(ends)
  mutate(
    starts_max = pmax(window_start_1, window_start_2),
    ends_min   = pmin(window_end_1,   window_end_2),
    temporal_overlap = starts_max <= ends_min
  ) %>%
  filter(temporal_overlap) %>%
  select(tag1, tag2)

intersection_counts <- 
  intersections_df |>
  group_by(tag1) |>
  count() |>
  rename(number_of_intersections = n) |>
  arrange(desc(number_of_intersections)) |>
  # remove self overlap!
  mutate(number_of_intersections = number_of_intersections - 1) |>
  rename(tag = tag1)

perimeter <- 
  all_polygons |>
  mutate(perimeter = st_length(st_cast(geometry, "MULTILINESTRING"))) |>
  as_tibble() |>
  dplyr::select(tag, perimeter) 

space_usage_nloggers_df <- data_grid_3 %>%
  dplyr::filter(!is.na(tag), !is.na(logger_id)) %>%
  dplyr::mutate(logger_id = as.character(logger_id)) %>%  # ensure consistent type
  dplyr::group_by(tag) %>%
  dplyr::summarise(space_usage_nloggers = dplyr::n_distinct(logger_id), .groups = "drop")

activity_hits_df <- data_grid_3 %>%
  dplyr::filter(!is.na(tag)) %>%
  dplyr::group_by(tag) %>%
  dplyr::summarise(activity_hits = dplyr::n(), .groups = "drop")

# ranking -----------------------------------------------------------------

poly_data_3 <- 
  data_grid_3 |>
  left_join(intersection_counts) |>
  left_join(perimeter) |>
  left_join(hr_total_loggers_df, by = "tag") |>
  left_join(space_usage_nloggers_df, by = "tag") |>
  left_join(activity_hits_df, by = "tag") |>
  arrange(desc(number_of_intersections), desc(perimeter)) |>
  mutate(row_index = row_number())

#write_csv(poly_data , here("data/full_data.csv"))

#temporal check
