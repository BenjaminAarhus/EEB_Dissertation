full_df <- dplyr::bind_rows(
  poly_data_3, poly_data_4, poly_data_5, poly_data_6, poly_data_7,
  poly_data_8, poly_data_9, poly_data_10, poly_data_11, poly_data_14
) %>%
  dplyr::mutate(
    # ensure numeric just in case they came in as character
    space_usage_nloggers = readr::parse_number(as.character(space_usage_nloggers)),
    hr_total_loggers     = readr::parse_number(as.character(hr_total_loggers)),
    space_usage_percent  = dplyr::if_else(
      is.finite(hr_total_loggers) & hr_total_loggers > 0,
      100 * space_usage_nloggers / hr_total_loggers,
      NA_real_
    ),
    # clamp to [0, 100] and optionally round
    space_usage_percent = pmin(pmax(space_usage_percent, 0), 100),
    space_usage_percent = round(space_usage_percent, 1)
  )
