# =============================================================================
# combine_backtest.R — merge output/backtest_<origin>.csv files and score them
# =============================================================================
for (f in list.files("R", full.names = TRUE)) source(f)
library(ggplot2)

files <- list.files("output", pattern = "^backtest_\\d{4}_.+\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No output/backtest_<origin>_<design>.csv files found")
res <- map_dfr(files, read_csv, show_col_types = FALSE)
message("Combined ", length(files), " origins, ", nrow(res), " player projections")

write_csv(res, "output/backtest_players.csv")
scores_by_year <- score_backtest(res, by_origin = TRUE)
scores_all     <- score_backtest(res, by_origin = FALSE)
print(scores_by_year, width = Inf)
print(scores_all, width = Inf)
write_csv(scores_by_year, "output/backtest_scores_by_year.csv")
write_csv(scores_all, "output/backtest_scores_overall.csv")

# Component models: K%, BB%, HR per 600, BABIP (model vs. regressed-average baseline)
comp_by_year <- score_components(res, by_origin = TRUE)
comp_all     <- score_components(res, by_origin = FALSE)
print(comp_all, width = Inf, n = Inf)
write_csv(comp_by_year, "output/component_scores_by_year.csv")
write_csv(comp_all, "output/component_scores_overall.csv")

cal <- scores_all %>%
  select(design, cover50, cover80, cover95) %>%
  pivot_longer(starts_with("cover"), names_to = "nominal", values_to = "empirical") %>%
  mutate(nominal = as.numeric(sub("cover", "", nominal)) / 100)
p <- ggplot(cal, aes(nominal, empirical, colour = design)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(size = 3) + geom_line() +
  coord_equal(xlim = c(0.4, 1), ylim = c(0.4, 1)) +
  labs(title = "Predictive interval calibration (wRC+)",
       x = "Nominal coverage", y = "Empirical coverage") +
  theme_minimal()
ggsave("output/calibration.png", p, width = 5, height = 5, dpi = 150)
