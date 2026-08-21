# Packages
library(readr)
library(dplyr)
library(stringr)
library(lubridate)
library(janitor)

# ---------------------------
# Inputs
# ---------------------------
trap_path   <- "data/woodmice.csv"          # mice/trap data
logger_path <- "data/logger_data_2025.csv"  # per-hit logger data
out_hits_21d <- "data/combined_logger_2025_first21d.csv"  # per-hit, 21 days after first capture

time_zone <- "UTC"  # for anchoring first-capture day at 00:00 in this zone

# ---------------------------
# Helpers
# ---------------------------
normalise_tag <- function(x) {
  x %>%
    as.character() %>% str_trim() %>% toupper() %>%
    str_replace_all("[:\\-\\s]", "") %>%
    str_replace_all("[^A-Z0-9]", "")
}

pick_col <- function(nms, candidates, what = "column") {
  hit <- intersect(candidates, nms)
  if (!length(hit)) stop(sprintf("Could not find %s. Looked for: %s\nAvailable: %s",
                                 what, paste(candidates, collapse = ", "), paste(nms, collapse = ", ")),
                         call. = FALSE)
  hit[1]
}

coerce_to_date <- function(x, tz = "UTC") {
  if (inherits(x, "Date"))   return(x)
  if (inherits(x, "POSIXt")) return(as_date(x, tz = tz))
  xc <- as.character(x)
  d1 <- suppressWarnings(ymd(xc, quiet = TRUE))
  d2 <- suppressWarnings(dmy(ifelse(is.na(d1), xc, NA), quiet = TRUE))
  d3 <- suppressWarnings(mdy(ifelse(is.na(d1) & is.na(d2), xc, NA), quiet = TRUE))
  coalesce(d1, d2, d3)
}

parse_dt_robust <- function(x, tz_out = "UTC") {
  x <- as.character(x)
  dt <- suppressWarnings(ymd_hms(x, tz = "UTC", quiet = TRUE))
  needs_fb <- is.na(dt)
  if (any(needs_fb)) {
    dt2 <- suppressWarnings(parse_date_time(
      x[needs_fb],
      orders = c("Ymd HMS","Ymd HM","Ymd",
                 "YmdTHMSz","YmdTHMz","YmdTHMS","YmdTHM",
                 "dmy HMS","dmy HM","dmy",
                 "mdy HMS","mdy HM","mdy"),
      tz = "UTC", quiet = TRUE
    ))
    dt[needs_fb] <- dt2
  }
  with_tz(dt, tzone = tz_out)
}

# ---------------------------
# 1) Trap: keep FIRST capture only per tag (retain ALL trap columns)
# ---------------------------
trap_raw <- read_csv(trap_path, show_col_types = FALSE) %>% clean_names()

trap_tag_col <- pick_col(names(trap_raw), c("tag_id","tag","full_id"), "trap tag column")
date_col     <- pick_col(names(trap_raw),
                         c("first_capture_date","sample_date","capture_date","first_trap_date","date_captured","date"),
                         "first-capture date column")

trap_first <- trap_raw %>%
  mutate(
    tag = normalise_tag(.data[[trap_tag_col]]),
    first_capture_date  = coerce_to_date(.data[[date_col]], tz = time_zone),
    first_capture_start = as_datetime(first_capture_date, tz = time_zone)  # 00:00 on that date
  ) %>%
  filter(nzchar(tag), !is.na(first_capture_date)) %>%
  group_by(tag) %>%
  slice_min(first_capture_date, with_ties = FALSE) %>%  # keep the entire earliest row per tag
  ungroup()

trap_first <- trap_first %>%
  mutate(
    # Pull from either 'repro' (clean_names) or 'Repro' (original), whichever exists
    repro_in = dplyr::coalesce(.data[["repro"]]),
    repro_in = stringr::str_to_upper(stringr::str_trim(as.character(repro_in))),
    # Recode to requested categories
    repro = dplyr::case_when(
      repro_in %in% c("A","D","N") ~ "NR",
      repro_in %in% c("P","G","L","S") ~ "R",
      TRUE ~ NA_character_      # or keep as repro_in if you want to retain other codes
    ),
    # Make it a factor (optional; adjust order as you prefer)
    repro = factor(repro, levels = c("R", "NR"))
  ) %>%
  select(-repro_in)





stopifnot(!any(duplicated(trap_first$tag)))
message(sprintf("Trap (first capture only): %d unique tags", nrow(trap_first)))

# ---------------------------
# 2) Logger hits: keep ALL columns; just add clean tag and parsed datetime
# ---------------------------
lg_raw <- read_csv(logger_path, show_col_types = FALSE) %>% clean_names()

lg_tag_col  <- pick_col(names(lg_raw), c("full_id","tag","tag_id"), "logger tag column")
lg_time_col <- pick_col(names(lg_raw), c("datetime","date_time","timestamp","dt_local","date"), "logger datetime column")

lg <- lg_raw %>%
  mutate(
    tag        = normalise_tag(.data[[lg_tag_col]]),
    datetime_s = as.character(.data[[lg_time_col]]),
    dt_local   = parse_dt_robust(datetime_s, tz_out = time_zone)
  ) %>%
  filter(nzchar(tag), !is.na(dt_local))

# Optional: de-dup exact duplicate hits (keeps all columns)
# lg <- lg %>% distinct()

# ---------------------------
# 3) Join (keep ALL columns) and filter to 21 days after first capture
# ---------------------------
# inner_join restricts to tags present in trap_first and attaches all trap columns.
# suffix ensures we don't overwrite same-named columns from logger; trap columns get "_trap".
hits_21d <- lg %>%
  inner_join(trap_first, by = "tag", suffix = c("", "_trap")) %>%
  mutate(win_end = first_capture_start + days(21)) %>%
  filter(dt_local >= first_capture_start, dt_local < win_end) %>%
  select(-win_end) %>%
  arrange(tag, dt_local)

message(sprintf("Per-hit rows within 21 days of first capture: %d | tags: %d",
                nrow(hits_21d), n_distinct(hits_21d$tag)))

# ---------------------------
# 4) Save (per-hit, 21-day window; ALL columns preserved)
# ---------------------------
write_csv(hits_21d, out_hits_21d, na = "")
message("Wrote: ", out_hits_21d)

# ---------------------------
# 5) (Optional) Quick duplicate diagnostics
# ---------------------------
dup_key <- hits_21d %>%
  count(tag, logger_id = .data[["logger_id"]], dt_local, name = "n") %>%
  filter(!is.na(logger_id), n > 1)

if (nrow(dup_key) > 0) {
  message(sprintf("Warning: %d duplicate (tag, logger_id, dt_local) keys found in 21-day hits.", nrow(dup_key)))
  # Uncomment to drop exact key duplicates:
  # hits_21d <- hits_21d %>% arrange(tag, logger_id, dt_local) %>%
  #   distinct(tag, logger_id, dt_local, .keep_all = TRUE)
  # write_csv(hits_21d, out_hits_21d, na = "")
}

