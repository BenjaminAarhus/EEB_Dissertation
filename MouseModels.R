# Packages
library(dplyr)
library(readr)
library(stringr)
library(glmmTMB)
library(DHARMa)
library(performance)   # optional: check_model
library(emmeans)       # optional: marginal means/contrasts
library(lubridate)
library(glmmTMB)
library(tidyr)
library(ggplot2)
library(forcats)
library(broom.mixed)   # tidy() for glmmTMB
library(ggeffects)     # ggpredict() for marginal effects
library(patchwork)
library(purrr)

# Your per-tag analysis data frame:
# One row per mouse (tag), with (example) columns:
#   hr_extent_m or hr_extent_ha (home-range extent, positive numeric)
#   activity_hits (total hits in 3-week window, count)
#   overlap_count or number_of_intersections (count)
#   ticks (numeric), wmhpv (A/P), sex, repro, jul_date
#   Grid, Site, Year (grouping factors)
# Replace 'df' below with your actual data frame name.
stopifnot(exists("df"))

# Harmonise column names (edit RHS names if yours differ)
df <- df %>%
  mutate(
    # Choose which HR metric you use as response: perimeter metres or area hectares
    hr_extent = readr::parse_number(as.character(hr_extent_m)),  # fallback
    activity_hits = readr::parse_number(as.character(activity_hits)),
    body_mass = readr::parse_number(as.character(body_mass)),
    overlap_count = readr::parse_number(as.character(number_of_intersections)),
    space_usage_percent = readr::parse_number(as.character(space_usage_percent)),
    ticks        = readr::parse_number(as.character(ticks)),
    wmhpv        = toupper(str_trim(as.character(coalesce(herpes_status)))),
    sex          = toupper(str_trim(as.character(sex))),
    repro        = str_trim(as.character(repro)),
    # Julian date (numeric day-of-year or similar):
    JulDate      = yday(date),
    Grid         = as.factor(grid),
    Site         = as.factor(site),
    Year         = as.factor(lubridate::year(date))
  ) %>%
  mutate(
    # Binary tick presence
    tick_bin = factor(ifelse(!is.na(ticks) & ticks > 0, ">0", "0"), levels = c("0", ">0")),
    # WMHPV as factor with A as baseline
    wmhpv = factor(ifelse(wmhpv %in% c("A","P"), wmhpv, NA), levels = c("A", "P")),
    # Clean sex/repro
    sex   = factor(ifelse(is.na(sex) | sex == "", NA, sex)),
    repro = factor(ifelse(is.na(repro) | repro == "", NA, repro)),
    # Scale continuous covariates to aid convergence and interpretability
    s_ticks   = as.numeric(ticks),
    s_JulDate = as.numeric(scale(JulDate))
  )

# HOME RANGE EXTENT

# 4a) Home range ~ Tick burden (continuous) + Sex + Repro + Body Mass + JulDate
m1_ticks <- glmmTMB(
  ticks ~ hr_extent + sex + repro + body_mass + s_JulDate + (1 | Grid/Site/Year),
  family = nbinom2(),
  data = df %>% filter(!is.na(ticks))
)

# 4b) Home range ~ Tick presence (0/>0) + Sex + Repro + JulDate
m1_tickbin <- glmmTMB(
  tick_bin ~ hr_extent + sex + repro + body_mass + s_JulDate + (1 | Grid/Site/Year),
  family = binomial(),
  data = df %>% filter(!is.na(tick_bin))
)

# 4c) Home range ~ WMHPV (A/P) + Sex + Repro
m2_wmhpv <- glmmTMB(
  wmhpv ~ hr_extent + sex + repro + body_mass + (1 | Grid/Site/Year),
  family = binomial(),
  data = df %>% filter(!is.na(wmhpv))
)

# ACTIVITY

# Continuous tick burden
m3_ticks <- glmmTMB(
  activity_hits ~ s_ticks + sex + repro + body_mass +  s_JulDate + (1 | Grid/Site/Year),
  family = truncated_nbinom2(),
  data = df %>% filter(!is.na(activity_hits), activity_hits >= 0, !is.na(s_ticks))
)

# Tick presence (0 vs >0)
m3_tickbin <- glmmTMB(
  activity_hits ~ tick_bin + sex + repro + body_mass + s_JulDate + (1 | Grid/Site/Year),
  family = truncated_nbinom2(),
  data = df %>% filter(!is.na(activity_hits), activity_hits >= 0, !is.na(tick_bin))
)

# Herpes
m4_wmhpv <- glmmTMB(
  activity_hits ~ wmhpv + sex + repro + body_mass + (1 | Grid/Site/Year),
  family = truncated_nbinom2(),
  data = df %>% filter(!is.na(activity_hits), activity_hits >= 0, !is.na(wmhpv))
)

# HOME RANGE OVERLAPS

# Continuous tick burden
m5_ticks <- glmmTMB(
  s_ticks ~ overlap_count + sex + repro + body_mass + s_JulDate + (1 | Grid/Site/Year),
  family = nbinom2(),
  data = df %>% filter(!is.na(overlap_count), overlap_count >= 0, !is.na(s_ticks))
)

# Tick presence (0 vs >0)
m5_tickbin <- glmmTMB(
  tick_bin ~ overlap_count + sex + repro + body_mass + s_JulDate + (1 | Grid/Site/Year),
  family = binomial(),
  data = df %>% filter(!is.na(overlap_count), overlap_count >= 0, !is.na(tick_bin))
)

# Herpes
m6_wmhpv <- glmmTMB(
  wmhpv ~ overlap_count + sex + repro + body_mass + (1 | Grid/Site/Year),
  family = binomial(),
  data = df %>% filter(!is.na(overlap_count), overlap_count >= 0, !is.na(wmhpv))
)

# Model summaries
summary(m1_ticks)
summary(m1_tickbin)
summary(m2_wmhpv)
summary(m3_ticks)
summary(m3_tickbin)
summary(m4_wmhpv)
summary(m5_ticks)
summary(m5_tickbin)
summary(m6_wmhpv)

# DHARMa residual diagnostics
for (m in list(m1_ticks, m1_tickbin, m2_wmhpv, m3_ticks, m3_tickbin, m4_wmhpv, m5_ticks, m5_tickbin, m6_wmhpv)) {
  if (inherits(m, "glmmTMB")) {
    sim <- DHARMa::simulateResiduals(m, n = 1000)
    plot(sim)  # look for overdispersion/ZI/patterns
  }
}

# Optional: compare NB vs ZI-NB for overlaps
# AIC(m5_ticks, m5_ticks_zi);  anova(m5_ticks, m5_ticks_zi)

# Optional: marginal means / contrasts (e.g., WMHPV effect on HR or Activity)
emmeans(m2_wmhpv, ~ wmhpv)
emmeans(m4_wmhpv, ~ wmhpv)
emmeans(m6_wmhpv, ~ wmhpv)

# ---------------------------
# Small helpers
# ---------------------------
scatter_loess <- function(dat, x, y, xlab, ylab, title, color = "steelblue") {
  nx <- n_distinct(dat[[x]])
  base <- ggplot(dat, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(alpha = 0.6, size = 1.6, color = color, na.rm = TRUE) +
    labs(x = xlab, y = ylab, title = title) + theme_minimal()
  if (nx >= 10) {
    base + geom_smooth(method = "gam", formula = y ~ s(x, k = 5), method.args = list(family = mgcv::nb()), color = "black", se = TRUE)
  } else {
    base + geom_smooth(method = "lm", formula = y ~ x, method.args = list(family = mgcv::nb()), color = "black", se = TRUE)
  }
}

box_violin <- function(dat, x, y, xlab, ylab, title, pal = NULL) {
  p <- ggplot(dat, aes(x = .data[[x]], y = .data[[y]], fill = .data[[x]])) +
    geom_violin(trim = FALSE, alpha = 0.7, color = NA) +
    geom_boxplot(width = 0.25, outlier.shape = NA, alpha = 0.9) +
    geom_jitter(width = 0.12, height = 0.05, size = 1, alpha = 0.35) +
    labs(x = xlab, y = ylab, title = title) +
    theme_minimal() + theme(legend.position = "none")
  if (!is.null(pal)) p <- p + scale_fill_manual(values = pal)
  p
}

assemble_triptych <- function(plots, title = NULL, ncol = 3) {
  plots_clean <- purrr::compact(plots)
  if (length(plots_clean) == 0) {
    warning("No plots available to assemble.")
    return(NULL)
  }
  wrap_plots(plots_clean, ncol = ncol, guides = "collect") +
    plot_annotation(title = title, tag_levels = "A") &
    theme(legend.position = "bottom")
}

# ---------------------------
# 1) Home range models
# ---------------------------

# m1_ticks: Tick burden ~ Home range (continuous)
if (exists("m1_ticks")) {
  p_m1_ticks <- df %>%
    dplyr::filter(is.finite(hr_extent), hr_extent > 0, !is.na(ticks)) %>%
    scatter_loess(
      x = "hr_extent", y = "ticks",
      xlab = "Home range extent (m)",
      ylab = "Tick burden (count at first capture)",
      title = "Home range extent by Tick Burden"
    )
  print(p_m1_ticks)
}

# m1_tickbin: Tick presence (0/>0) ~ Home range
# (Binary response shown as jittered points with a logistic smooth)
if (exists("m1_tickbin")) {
  p_m1_tickbin <- df %>%
    dplyr::filter(is.finite(hr_extent), hr_extent > 0, !is.na(tick_bin)) %>%
    ggplot2::ggplot(ggplot2::aes(x = hr_extent,
                                 y = as.numeric(tick_bin == ">0"))) +
    ggplot2::geom_jitter(height = 0.05, width = 0, alpha = 0.4, size = 1.1,
                         color = "steelblue") +
    ggplot2::geom_smooth(method = "glm",
                         method.args = list(family = stats::binomial()),
                         formula = y ~ x, se = TRUE, color = "black") +
    ggplot2::scale_y_continuous(breaks = c(0, 1), labels = c("0", ">0")) +
    ggplot2::labs(
      x = "Home range extent (m)",
      y = "Tick presence (0 vs >0)",
      title = "Home range extent by Tick presence"
    ) +
    ggplot2::theme_minimal()
  print(p_m1_tickbin)
}

# m2_wmhpv: WMHPV (A/P) ~ Home range
# (Binary response shown as jittered points with a logistic smooth)
if (exists("m2_wmhpv")) {
  p_m2_wmhpv <- df %>%
    dplyr::filter(is.finite(hr_extent), hr_extent > 0, !is.na(wmhpv)) %>%
    ggplot2::ggplot(ggplot2::aes(x = hr_extent,
                                 y = as.numeric(wmhpv == "P"))) +
    ggplot2::geom_jitter(height = 0.05, width = 0, alpha = 0.4, size = 1.1,
                         color = "steelblue") +
    ggplot2::geom_smooth(method = "glm",
                         method.args = list(family = stats::binomial()),
                         formula = y ~ x, se = TRUE, color = "black") +
    ggplot2::scale_y_continuous(breaks = c(0, 1), labels = c("A", "P")) +
    ggplot2::labs(
      x = "Home range extent (m)",
      y = "WMHV (Absence vs Presence)",
      title = "Home range extent by WMHV"
    ) +
    ggplot2::theme_minimal()
  print(p_m2_wmhpv)
}

# Home range triplet: p_m1_ticks, p_m1_tickbin, p_m2_wmhpv
if (exists("p_m1_ticks") || exists("p_m1_tickbin") || exists("p_m2_wmhpv")) {
  fig_home_range <- assemble_triptych(
    plots = list(
      if (exists("p_m1_ticks"))   p_m1_ticks   else NULL,
      if (exists("p_m1_tickbin")) p_m1_tickbin else NULL,
      if (exists("p_m2_wmhpv"))   p_m2_wmhpv   else NULL
    ),
    title = "Home range extent models"
  )
  if (!is.null(fig_home_range)) {
    print(fig_home_range)
    ggsave("outputs/fig_home_range_triptych.png",
           fig_home_range, width = 12, height = 4, dpi = 300)
  }
}

# ---------------------------
# 2) Activity models
# ---------------------------

# m3_ticks: Activity ~ Tick (continuous)
if (exists("m3_ticks")) {
  p_m3_ticks <- df %>%
    filter(!is.na(activity_hits), activity_hits >= 0, !is.na(ticks)) %>%
    scatter_loess(x = "ticks", y = "activity_hits",
                  xlab = "Tick burden (count at first capture)",
                  ylab = "Total logger hits (first 21 days)",
                  title = "Tick burden by Logger activity")
  print(p_m3_ticks)
}

# m3_tickbin: Activity ~ Tick presence (0/>0)
if (exists("m3_tickbin")) {
  p_m3_tickbin <- df %>%
    filter(!is.na(activity_hits), activity_hits >= 0, !is.na(tick_bin)) %>%
    box_violin(x = "tick_bin", y = "activity_hits",
               xlab = "Tick presence (0 vs >0)",
               ylab = "Total logger hits (first 21 days)",
               title = "Tick presence by Logger activity")
  print(p_m3_tickbin)
}

# m4_wmhpv: Activity ~ WMHPV (Absent/Present)
if (exists("m4_wmhpv")) {
  p_m4_wmhpv <- df %>%
    filter(!is.na(activity_hits), activity_hits >= 0, !is.na(wmhpv)) %>%
    box_violin(x = "wmhpv", y = "activity_hits",
               xlab = "WMHV (Absence vs Presence)",
               ylab = "Total logger hits (first 21 days)",
               title = "WMHV by Logger activity",
               pal = c("#66c2a5", "#fc8d62"))
  print(p_m4_wmhpv)
}

# Activity triplet (p_m3_ticks, p_m3_tickbin, p_m4_wmhpv)
if (exists("p_m3_ticks") || exists("p_m3_tickbin") || exists("p_m4_wmhpv")) {
  fig_activity <- assemble_triptych(
    plots = list(
      if (exists("p_m3_ticks"))   p_m3_ticks   else NULL,
      if (exists("p_m3_tickbin")) p_m3_tickbin else NULL,
      if (exists("p_m4_wmhpv"))   p_m4_wmhpv   else NULL
    ),
    title = "Activity models"
  )
  if (!is.null(fig_activity)) {
    print(fig_activity)
    ggsave("outputs/fig_activity_triptych.png",
           fig_activity, width = 12, height = 4, dpi = 300)
  }
}

# ---------------------------
# 3) Overlap models
# ---------------------------

# m5_ticks: Tick burden ~ Overlap (continuous)
if (exists("m5_ticks")) {
  p_m5_ticks <- df %>%
    dplyr::filter(!is.na(overlap_count), overlap_count >= 0, !is.na(ticks)) %>%
    scatter_loess(
      x = "overlap_count", y = "ticks",
      xlab = "Home range overlap count",
      ylab = "Tick burden (count at first capture)",
      title = "Home range overlap by Tick burden"
    )
  print(p_m5_ticks)
}

# m5_tickbin: Tick presence (0/>0) ~ Overlap
# (Binary response with logistic smooth)
if (exists("m5_tickbin")) {
  p_m5_tickbin <- df %>%
    dplyr::filter(!is.na(overlap_count), overlap_count >= 0, !is.na(tick_bin)) %>%
    ggplot2::ggplot(ggplot2::aes(x = overlap_count,
                                 y = as.numeric(tick_bin == ">0"))) +
    ggplot2::geom_jitter(height = 0.05, width = 0, alpha = 0.4, size = 1.1,
                         color = "steelblue") +
    ggplot2::geom_smooth(method = "glm",
                         method.args = list(family = stats::binomial()),
                         formula = y ~ x, se = TRUE, color = "black") +
    ggplot2::scale_y_continuous(breaks = c(0, 1), labels = c("0", ">0")) +
    ggplot2::labs(
      x = "Home range overlap count",
      y = "Tick presence (0 vs >0)",
      title = "Home range overlap by Tick presence"
    ) +
    ggplot2::theme_minimal()
  print(p_m5_tickbin)
}

# m6_wmhpv: WMHPV (A/P) ~ Overlap
# (Binary response with logistic smooth)
if (exists("m6_wmhpv")) {
  p_m6_wmhpv <- df %>%
    dplyr::filter(!is.na(overlap_count), overlap_count >= 0, !is.na(wmhpv)) %>%
    ggplot2::ggplot(ggplot2::aes(x = overlap_count,
                                 y = as.numeric(wmhpv == "P"))) +
    ggplot2::geom_jitter(height = 0.05, width = 0, alpha = 0.4, size = 1.1,
                         color = "steelblue") +
    ggplot2::geom_smooth(method = "glm",
                         method.args = list(family = stats::binomial()),
                         formula = y ~ x, se = TRUE, color = "black") +
    ggplot2::scale_y_continuous(breaks = c(0, 1), labels = c("A", "P")) +
    ggplot2::labs(
      x = "Home range overlap count",
      y = "WMHV (Absence vs Presence)",
      title = "Home range overlap by WMHV"
    ) +
    ggplot2::theme_minimal()
  print(p_m6_wmhpv)
}

# Overlap triplet: p_m5_ticks, p_m5_tickbin, p_m6_wmhpv
if (exists("p_m5_ticks") || exists("p_m5_tickbin") || exists("p_m6_wmhpv")) {
  fig_overlap <- assemble_triptych(
    plots = list(
      if (exists("p_m5_ticks"))   p_m5_ticks   else NULL,
      if (exists("p_m5_tickbin")) p_m5_tickbin else NULL,
      if (exists("p_m6_wmhpv"))   p_m6_wmhpv   else NULL
    ),
    title = "Home range overlap models"
  )
  if (!is.null(fig_overlap)) {
    print(fig_overlap)
    ggsave("outputs/fig_overlap_triptych.png",
           fig_overlap, width = 12, height = 4, dpi = 300)
  }
}

# HR ~ Sex
p_hr_sex <- df %>%
  filter(is.finite(hr_extent), hr_extent > 0, !is.na(sex)) %>%
  box_violin(x = "sex", y = "hr_extent",
             xlab = "Sex", ylab = "Home range extent",
             title = "Home range by Sex")
print(p_hr_sex)

# HR ~ Reproduction
p_hr_repro <- df %>%
  filter(is.finite(hr_extent), hr_extent > 0, !is.na(repro)) %>%
  box_violin(x = "repro", y = "hr_extent",
             xlab = "Reproductive status", ylab = "Home range extent",
             title = "Home range by Reproduction")
print(p_hr_repro)

# HR ~ JulDate
p_hr_jul <- df %>%
  filter(is.finite(hr_extent), hr_extent > 0, !is.na(JulDate)) %>%
  scatter_loess(x = "JulDate", y = "hr_extent",
                xlab = "Julian date (day of year)",
                ylab = "Home range extent",
                title = "Home range vs Julian date")
print(p_hr_jul)

# Activity ~ Sex
p_act_sex <- df %>%
  filter(!is.na(activity_hits), !is.na(sex)) %>%
  box_violin(x = "sex", y = "activity_hits",
             xlab = "Sex", ylab = "Total hits (first 3 weeks)",
             title = "Activity by Sex")
print(p_act_sex)

# Activity ~ Reproduction
p_act_repro <- df %>%
  filter(!is.na(activity_hits), !is.na(repro)) %>%
  box_violin(x = "repro", y = "activity_hits",
             xlab = "Reproductive status", ylab = "Total hits (first 3 weeks)",
             title = "Activity by Reproduction")
print(p_act_repro)

# Activity ~ JulDate
p_act_jul <- df %>%
  filter(!is.na(activity_hits), !is.na(JulDate)) %>%
  scatter_loess(x = "JulDate", y = "activity_hits",
                xlab = "Julian date (day of year)",
                ylab = "Total hits (first 3 weeks)",
                title = "Activity vs Julian date")
print(p_act_jul)

# Overlap ~ Sex
p_ovl_sex <- df %>%
  filter(!is.na(overlap_count), !is.na(sex)) %>%
  box_violin(x = "sex", y = "overlap_count",
             xlab = "Sex", ylab = "Overlap count",
             title = "Overlap by Sex")
print(p_ovl_sex)

# Overlap ~ Reproduction
p_ovl_repro <- df %>%
  filter(!is.na(overlap_count), !is.na(repro)) %>%
  box_violin(x = "repro", y = "overlap_count",
             xlab = "Reproductive status", ylab = "Overlap count",
             title = "Overlap by Reproduction")
print(p_ovl_repro)

# Overlap ~ JulDate
p_ovl_jul <- df %>%
  filter(!is.na(overlap_count), !is.na(JulDate)) %>%
  scatter_loess(x = "JulDate", y = "overlap_count",
                xlab = "Julian date (day of year)",
                ylab = "Overlap count",
                title = "Overlap vs Julian date")
print(p_ovl_jul)









