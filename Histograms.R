library(dplyr)
library(readr)
library(stringr)
library(lubridate)
library(janitor)
library(ggplot2)
library(tidyr)

# Use your per-tag table here
# full_df <- readr::read_csv("data/your_per_tag_table.csv", show_col_types = FALSE)

stopifnot(exists("full_df"))
df <- df_first_capture %>% clean_names()

# Optional: standardise/rename to expected column names (change RHS to your names if needed)
df <- df %>%
  rename(
    # change these RHS names only if your columns are named differently
    hr_extent_m            = hr_extent_m,
    number_of_intersections = number_of_intersections,
    space_usage_nloggers    = space_usage_nloggers,
    activity_hits           = activity_hits,
    ticks                   = ticks,
    herpes_status           = herpes_status,
    first_capture_date      = first_capture_date
  ) %>%
  mutate(
    # Ensure numeric
    across(c(hr_extent_m, number_of_intersections,
             space_usage_nloggers, activity_hits, ticks),
           ~ readr::parse_number(as.character(.x))),
    # Clean infection/demography
    herpes_status = toupper(str_trim(as.character(herpes_status))),
    sex   = if ("sex" %in% names(.))   toupper(str_trim(as.character(sex)))   else NA_character_,
    age   = if ("age" %in% names(.))   str_trim(as.character(age))            else NA_character_,
    repro = if ("repro" %in% names(.)) str_trim(as.character(repro))          else NA_character_,
    # Tick presence bin
    tick_bin = case_when(is.na(ticks) ~ NA_character_, ticks == 0 ~ "0", ticks > 0 ~ ">0"),
    tick_bin = factor(tick_bin, levels = c("0", ">0"))
  )

# Helper: Freedman–Diaconis binwidth (for continuous, skewed)
fd_binwidth <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  2 * IQR(x) / (length(x)^(1/3))
}

# Clean and compute a data-driven binwidth
df_ext <- df %>%
  dplyr::mutate(hr_extent_m = readr::parse_number(as.character(hr_extent_m))) %>%
  dplyr::filter(is.finite(hr_extent_m), !is.na(hr_extent_m), hr_extent_m >= 0)

bw <- fd_binwidth(df_ext$hr_extent_m)
if (!is.finite(bw) || bw <= 0) {
  rng <- range(df_ext$hr_extent_m, na.rm = TRUE)
  bw <- (rng[2] - rng[1]) / 30
}


# 1) Movement metrics ---------------------------------------------

# HR extent (m) — skewed; show log x-scale
p_hr_extent <- ggplot2::ggplot(df_ext, ggplot2::aes(x = hr_extent_m)) +
  ggplot2::geom_histogram(binwidth = bw, color = "white", fill = "steelblue", boundary = 0) +
  ggplot2::scale_x_continuous(labels = scales::comma) +
  ggplot2::labs(
    x = "Home-range extent (perimeter, m)",
    y = "Number of mice",
    title = "Distribution of home-range extent (linear scale)"
  ) +
  ggplot2::theme_minimal()

# Overlaps (count)
p_overlaps <- df %>%
  filter(!is.na(number_of_intersections)) %>%
  ggplot(aes(x = number_of_intersections)) +
  geom_histogram(binwidth = 1, boundary = -0.5, color = "white", fill = "darkseagreen") +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  labs(x = "Home-range overlaps (count)", y = "Count of mice",
       title = "Distribution of overlap counts") +
  theme_minimal()

# Space usage (percent)
p_usage <- df %>%
  filter(!is.na(space_usage_percent)) %>%
  ggplot(aes(x = space_usage_percent)) +
  geom_histogram(binwidth = 1, boundary = -0.5, color = "white", fill = "mediumpurple") +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  labs(x = "Percentage of home range loggers visited (3-week window)", y = "Count of mice",
       title = "Distribution of space usage") +
  theme_minimal()

# Activity (total hits)
p_activity <- df %>%
  filter(!is.na(activity_hits), activity_hits >= 0) %>%
  ggplot(aes(x = activity_hits)) +
  geom_histogram(binwidth = fd_binwidth(df$activity_hits), color = "white", fill = "coral") +
  labs(x = "Total hits (3-week window)", y = "Count of mice",
       title = "Distribution of activity (hits)") +
  theme_minimal()
# If very skewed: + scale_x_continuous(trans = "log1p")

# 2) Infection / demography ---------------------------------------

# Ticks (continuous)
p_ticks <- df %>%
  filter(!is.na(ticks), ticks >= 0) %>%
  ggplot(aes(x = ticks)) +
  geom_histogram(binwidth = max(1, fd_binwidth(df$ticks)), color = "white", fill = "steelblue") +
  labs(x = "Tick burden (count at first capture)", y = "Count of mice",
       title = "Distribution of tick burden") +
  theme_minimal()

# Tick presence (0 vs >0) — bar (not a histogram)
p_tick_bin <- df %>%
  filter(!is.na(tick_bin)) %>%
  ggplot(aes(x = tick_bin, fill = tick_bin)) +
  geom_bar() +
  scale_fill_manual(values = c("0" = "#8da0cb", ">0" = "#e78ac3")) +
  labs(x = "Tick presence", y = "Count of mice", fill = "Ticks",
       title = "Tick presence (0 vs >0)") +
  theme_minimal() +
  theme(legend.position = "none")

# Herpes (A/P) — bar
p_herpes <- df %>%
  filter(!is.na(herpes_status), herpes_status %in% c("A","P")) %>%
  ggplot(aes(x = herpes_status, fill = herpes_status)) +
  geom_bar() +
  scale_fill_manual(values = c("A" = "#66c2a5", "P" = "#fc8d62")) +
  labs(x = "Herpes status (WMHPV)", y = "Count of mice", fill = "WMHPV",
       title = "Herpes status (A vs P)") +
  theme_minimal() +
  theme(legend.position = "none")

# Sex / Age / Repro — bars
p_sex <- df %>%
  filter(!is.na(sex), nzchar(sex)) %>%
  ggplot(aes(x = sex)) + geom_bar(fill = "grey50") +
  labs(x = "Sex", y = "Count of mice", title = "Sex distribution") +
  theme_minimal()

p_age <- df %>%
  filter(!is.na(age), nzchar(age)) %>%
  ggplot(aes(x = age)) + geom_bar(fill = "grey60") +
  labs(x = "Age class", y = "Count of mice", title = "Age distribution") +
  theme_minimal()

p_repro <- df %>%
  filter(!is.na(repro), nzchar(repro)) %>%
  ggplot(aes(x = repro)) + geom_bar(fill = "grey70") +
  labs(x = "Reproductive status", y = "Count of mice", title = "Reproductive status distribution") +
  theme_minimal()

# Faceted versions (optional): e.g., HR extent by sex
p_hr_by_sex <- df %>%
  filter(!is.na(hr_extent_m), hr_extent_m > 0, !is.na(sex), nzchar(sex)) %>%
  ggplot(aes(x = hr_extent_m)) +
  geom_histogram(binwidth = fd_binwidth(df$hr_extent_m), color = "white", fill = "steelblue") +
  scale_x_continuous(trans = "log10") +
  facet_wrap(~ sex) +
  labs(x = "Home-range extent (ha, log10)", y = "Count of mice",
       title = "HR extent by sex") +
  theme_minimal()

# 3) Temporal context (first-capture counts per week/month) -------

if ("first_capture_date" %in% names(df)) {
  df_dates <- df %>%
    mutate(first_date = if (inherits(first_capture_date, "Date"))
      first_capture_date else as.Date(first_capture_date),
      week_start  = floor_date(first_date, unit = "week", week_start = 1),
      month_start = floor_date(first_date, unit = "month"))
  
  p_week <- df_dates %>%
    filter(!is.na(week_start)) %>%
    count(week_start) %>%
    ggplot(aes(x = week_start, y = n)) +
    geom_col(fill = "grey40") +
    labs(x = "Week (start)", y = "Number of first captures",
         title = "First captures per week") +
    theme_minimal()
  
  p_month <- df_dates %>%
    filter(!is.na(month_start)) %>%
    count(month_start) %>%
    ggplot(aes(x = month_start, y = n)) +
    geom_col(fill = "grey50") +
    labs(x = "Month", y = "Number of first captures",
         title = "First captures per month") +
    theme_minimal()
  
  print(p_week); print(p_month)
}

# Print key plots
print(p_hr_extent)
print(p_overlaps)
print(p_usage)
print(p_activity)
print(p_ticks)
print(p_tick_bin)
print(p_herpes)
print(p_sex); print(p_age); print(p_repro)

# Optional: save
# ggsave("outputs/hist_hr_extent.png", p_hr_extent, width = 7, height = 4, dpi = 150)
# ggsave("outputs/hist_perimeter.png", p_perimeter, width = 7, height = 4, dpi = 150)
# ggsave("outputs/hist_overlaps.png", p_overlaps, width = 7, height = 4, dpi = 150)
# ggsave("outputs/hist_usage.png", p_usage, width = 7, height = 4, dpi = 150)
# ggsave("outputs/hist_activity.png", p_activity, width = 7, height = 4, dpi = 150)
# ggsave("outputs/hist_ticks.png", p_ticks, width = 7, height = 4, dpi = 150)
# ggsave("outputs/bar_tick_presence.png", p_tick_bin, width = 6, height = 4, dpi = 150)
# ggsave("outputs/bar_herpes.png", p_herpes, width = 6, height = 4, dpi = 150)
