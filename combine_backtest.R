# =============================================================================
# combine_backtest.R — merge output/backtest_<origin>.csv files and score them
# =============================================================================
for (f in list.files("R", full.names = TRUE)) source(f)
library(ggplot2)

files <- list.files("output", pattern = "^backtest_\\d{4}\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No output/backtest_<origin>.csv files found")
res <- map_dfr(files, read_csv, show_col_types = FALSE)
message("Combined ", length(files), " origins, ", nrow(res), " player projections")

write_csv(res, "output/backtest_players.csv")
scores_by_year <- score_backtest(res, by_origin = TRUE)
scores_all     <- score_backtest(res, by_origin = FALSE)
print(scores_by_year, width = Inf)
print(scores_all, width = Inf)
write_csv(scores_by_year, "output/backtest_scores_by_year.csv")
write_csv(scores_all, "output/backtest_scores_overall.csv")

cal <- tibble(nominal = c(0.5, 0.8, 0.95),
              empirical = unlist(scores_all[c("cover50", "cover80", "cover95")]))
p <- ggplot(cal, aes(nominal, empirical)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(size = 3) + geom_line() +
  coord_equal(xlim = c(0.4, 1), ylim = c(0.4, 1)) +
  labs(title = "Predictive interval calibration (wRC+)",
       x = "Nominal coverage", y = "Empirical coverage") +
  theme_minimal()
ggsave("output/calibration.png", p, width = 5, height = 5, dpi = 150)
