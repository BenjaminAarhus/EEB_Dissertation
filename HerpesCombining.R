library(dplyr)
library(stringr)
library(readr)
library(janitor)


combined_2024 <- read_csv("data/combined_logger_2024_first21d.csv", na = c("", "NA", "na", "-", "–", "—"), col_types = cols(.default = col_guess(), body_length = col_double(), sera_u_l = col_double(), fec_bijou = col_double(), bijou_g = col_double()), show_col_types = FALSE)
combined_2025 <- read_csv("data/combined_logger_2025_first21d.csv", na = c("", "NA", "na", "-", "–", "—"), col_types = cols(.default = col_guess(), body_length = col_double(), sera_u_l = col_double(), fec_bijou = col_double(), bijou_g = col_double()), show_col_types = FALSE)
combined <- bind_rows(combined_2024, combined_2025)

# Clean names and normalise tag
combined <- combined |>
  janitor::clean_names()

combined <- combined |>
  filter(!is.na(x), !is.na(y), !is.na(age), !is.na(sex), !is.na(repro), !is.na(ticks))

normalise_tag <- function(x) {
  x %>% as.character() %>% str_trim() %>% toupper() %>%
    str_replace_all("[:\\-\\s]", "") %>% str_replace_all("[^A-Z0-9]", "")
}
last2 <- function(x) stringr::str_extract(as.character(x), "\\d{2}$")
last3 <- function(x) stringr::str_extract(as.character(x), "\\d{3}$")

# Find a tag column and normalise it (keep everything else as-is)
tag_col <- intersect(names(combined), c("tag","full_id","tag_id"))[1]
if (is.na(tag_col)) stop("Could not find a tag/full_id/tag_id column in 'combined'.")
combined <- combined %>%
  mutate(tag = normalise_tag(.data[[tag_col]]))

# If herpes is already in 'combined', standardise it
hpv_col <- NULL
if ("wmhpv" %in% names(combined)) hpv_col <- "wmhpv"
if (is.null(hpv_col) && "hpv_status" %in% names(combined)) hpv_col <- "hpv_status"

if (!is.null(hpv_col)) {
  combined_with_hpv <- combined %>%
    mutate(
      herpes_status = toupper(str_trim(as.character(.data[[hpv_col]]))),
      herpes_status = ifelse(herpes_status %in% c("A","P"), herpes_status, NA_character_)
    )
  message("Used herpes status already present in combined (column: ", hpv_col, ").")
} else {
  # Otherwise, map herpes from CleanPCRs.csv by tag suffix (2–3 digits)
  pcr <- readr::read_csv("data/CleanPCRs.csv", show_col_types = FALSE) %>%
    janitor::clean_names(replace = c("µ" = "u", "μ" = "u")) %>%  # optional: handle micro symbol
    dplyr::mutate(
      tagid_raw = as.character(tag_id),                # <-- only tag_id
      wmhpv     = toupper(stringr::str_trim(as.character(wmhpv))),
      tagid_dig = stringr::str_extract(tagid_raw, "\\d{1,3}$"),
      n_digits  = nchar(tagid_dig)
    ) %>%
    dplyr::filter(!is.na(tagid_dig), n_digits %in% c(2, 3))
  
  # Unique suffix maps from combined tags
  keys <- combined %>%
    distinct(tag) %>%
    mutate(id3 = last3(tag), id2 = last2(tag))
  
  map3 <- keys %>%
    filter(!is.na(id3)) %>%
    add_count(id3, name = "n") %>%
    filter(n == 1) %>%
    select(id3, tag)
  
  map2 <- keys %>%
    filter(!is.na(id2)) %>%
    add_count(id2, name = "n") %>%
    filter(n == 1) %>%
    select(id2, tag)
  
  # Prefer 3-digit unique matches, then 2-digit for remaining tags
  p3 <- pcr %>%
    filter(n_digits == 3) %>%
    mutate(id3 = str_pad(tagid_dig, width = 3, pad = "0")) %>%
    inner_join(map3, by = "id3")
  
  already <- unique(p3$tag)
  
  p2 <- pcr %>%
    filter(n_digits == 2) %>%
    mutate(id2 = str_pad(tagid_dig, width = 2, pad = "0")) %>%
    inner_join(map2, by = "id2") %>%
    filter(!(tag %in% already))
  
  pcr_matches <- bind_rows(p3, p2)
  
  # Choose one A/P per tag: most frequent value
  hpv_by_tag <- pcr_matches %>%
    filter(wmhpv %in% c("A","P")) %>%
    count(tag, wmhpv, name = "n") %>%
    group_by(tag) %>%
    slice_max(n, with_ties = TRUE) %>%
    slice(1) %>%   # if tie, take first encountered
    ungroup() %>%
    transmute(tag, herpes_status = wmhpv)
  
  combined_with_hpv <- combined %>%
    left_join(hpv_by_tag, by = "tag")
  
  # Diagnostics
  n_tag_total <- dplyr::n_distinct(combined$tag)
  n_tag_hpv   <- dplyr::n_distinct(hpv_by_tag$tag)
  message(sprintf("Herpes mapped for %d of %d tags (%.1f%%) via CleanPCRs.csv",
                  n_tag_hpv, n_tag_total, 100 * n_tag_hpv / max(1, n_tag_total)))
}

# Save (optional)
readr::write_csv(combined_with_hpv, "data/combined_full_herpes.csv", na = "")




