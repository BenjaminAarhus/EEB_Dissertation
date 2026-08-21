
library(janitor)
library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(corrplot)




id_col <- "tag_id"

# Now run the correlation test

full_df <- full_df %>%
  dplyr::rename(hr_extent_m = perimeter)

vars <- c("hr_extent_m", "number_of_intersections", "space_usage_nloggers", "activity_hits")

# Create two distinct dfs, one with the individual mice and one including all their logger hits
full_df <- full_df[with(full_df, order(date_trap)),]
df_first_capture <- full_df[match(unique(full_df$tag), full_df$tag),]
write_csv(full_df, "data/full_data.csv")
write_csv(df_first_capture, "data/full_data_individuals.csv")

# 1) Build a clean numeric data.frame X with just these variables
X <- df_first_capture %>%
  dplyr::select(dplyr::any_of(vars)) %>%
  # Coerce to numeric (handles sf units like "123 m" and "-" placeholders)
  dplyr::mutate(dplyr::across(everything(), ~ readr::parse_number(as.character(.x)))) %>%
  as.data.frame()

# Drop unusable columns (too few points or zero variance)
keep_cols <- sapply(X, function(z) sum(!is.na(z)) >= 3 && stats::var(z, na.rm = TRUE) > 0)
if (!all(keep_cols)) {
  message("Dropping columns (insufficient data or zero variance): ",
          paste(names(X)[!keep_cols], collapse = ", "))
}
X <- X[keep_cols]
X <- as.data.frame(X)  # ensure data frame

m <- ncol(X)
stopifnot(m >= 2)      # need at least two usable columns
cn <- colnames(X)

# Spearman correlation matrix (pairwise complete obs)
R <- stats::cor(X, method = "spearman", use = "pairwise.complete.obs")

# p-values via cor.test (base R) — guard inner loop when i == m
P <- matrix(NA_real_, m, m, dimnames = list(cn, cn))
diag(P) <- 0
for (i in seq_len(m)) {
  if (i == m) break
  for (j in (i + 1):m) {
    xi <- X[[i]]
    xj <- X[[j]]
    idx <- stats::complete.cases(xi, xj)
    if (sum(idx) >= 3) {
      ct <- suppressWarnings(stats::cor.test(xi[idx], xj[idx], method = "spearman", exact = FALSE))
      P[i, j] <- P[j, i] <- unname(ct$p.value)
    } else {
      P[i, j] <- P[j, i] <- NA_real_
    }
  }
}

# Inspect matrices
R
P

# Optional quick heatmap (blank nonsignificant cells)
df_plot <- as.data.frame(R) %>%
  transform(var1 = rownames(R)) %>%
  tidyr::pivot_longer(-var1, names_to = "var2", values_to = "rho") %>%
  dplyr::left_join(
    as.data.frame(P) %>% transform(var1 = rownames(P)) %>%
      tidyr::pivot_longer(-var1, names_to = "var2", values_to = "p"),
    by = c("var1", "var2")
  ) %>%
  dplyr::mutate(sig = p < 0.05,
                rho_plot = ifelse(sig, rho, NA_real_))

ggplot(df_plot, aes(var1, var2, fill = rho_plot)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#7fc97f", mid = "white", high = "#fdc086",
                       midpoint = 0, na.value = "grey90", name = "Spearman ρ") +
  geom_text(aes(label = ifelse(sig, sprintf("%.2f", rho), "")), size = 3) +
  coord_fixed() +
  labs(x = NULL, y = NULL, title = "Spearman correlations matrix") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



# Nice labels for each variable (names must match the column names you used in X/R)
labs_map <- c(
  hr_extent_m              = "Home-range extent (m)",
  number_of_intersections  = "Home-range overlaps (count)",
  space_usage_nloggers     = "Distinct loggers (3 wk)",
  activity_hits            = "Total hits (3 wk)"
)

# Ensure a consistent order on both axes (use the order in labs_map)
axis_levels <- names(labs_map)

# Build df_plot as before, then relabel axes
df_plot_lab <- df_plot %>%
  mutate(
    var1 = factor(var1, levels = axis_levels, labels = labs_map[axis_levels]),
    var2 = factor(var2, levels = axis_levels, labels = labs_map[axis_levels])
  )

ggplot(df_plot_lab, aes(x = var1, y = var2, fill = rho_plot)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#7fc97f", mid = "white", high = "#fdc086",
                       midpoint = 0, na.value = "grey90", name = "Spearman ρ") +
  geom_text(aes(label = ifelse(sig, sprintf("%.2f", rho), "")), size = 3) +
  coord_fixed() +
  labs(x = NULL, y = NULL, title = "Spearman correlations matrix") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))











