# =============================================================================
# run_backtest.R — rolling-origin evaluation vs. a Marcel baseline
#   For each origin T: fit on targets 2016..T using only data <= T,
#   project T+1, score against actual T+1 wRC+ (hitters with >= 200 PA).
# =============================================================================
for (f in list.files("R", full.names = TRUE)) source(f)

dat <- load_all_data(seasons = 2015:2026)

# Tip: while iterating, use origins = 2025 and chains = 2, iter = 1000.
res <- run_backtest(
  dat,
  origins  = 2021:2025,             # targets 2022-2026 (skips 2020 as a target)
  ndraws   = 1000,
  fit_args = list(chains = 4, iter = 1500, warmup = 750, threads = 2)
)

dir.create("output", showWarnings = FALSE)
write_csv(res, "output/backtest_players.csv")

scores_by_year <- score_backtest(res, by_origin = TRUE)
scores_all     <- score_backtest(res, by_origin = FALSE)
print(scores_by_year, width = Inf)
print(scores_all, width = Inf)
write_csv(scores_by_year, "output/backtest_scores_by_year.csv")
write_csv(scores_all, "output/backtest_scores_overall.csv")

comp_all <- score_components(res, by_origin = FALSE)
print(comp_all, width = Inf, n = Inf)
write_csv(score_components(res, by_origin = TRUE), "output/component_scores_by_year.csv")
write_csv(comp_all, "output/component_scores_overall.csv")

# Calibration plot: nominal vs empirical coverage
library(ggplot2)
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
