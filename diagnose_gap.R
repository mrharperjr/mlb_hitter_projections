# =============================================================================
# diagnose_gap.R — where do ZiPS/Steamer beat us on a component?  (default: K%)
# =============================================================================
#   COMPONENT=k Rscript diagnose_gap.R          (k, bb, hr600)
# Input: output/projection_comparison_players.csv (from compare_projections.R).
# 1. Error anatomy per method: bias, error spread, and the slope of actual on projected.
#    How much of the gap is bias at all (K%: bias^2 is only ~1% of our MSE)?
# 2. Encompassing regression: actual ~ model + systems. A positive coefficient on the systems
#    after controlling for our projection = information we lack.
# 3. RMSE by age, by actual PA, by projected level, by year: where the systems win.
for (f in list.files("R", full.names = TRUE)) source(f)
comp <- Sys.getenv("COMPONENT", "k")
x <- readr::read_csv("output/projection_comparison_players.csv", show_col_types = FALSE,
                     col_types = readr::cols(fg_id = readr::col_character(), .default = readr::col_guess())) %>%
  filter(component == comp)
if (nrow(x) == 0) stop("No rows for component ", comp, "; run compare_projections.R first")
systems <- intersect(c("steamer", "zips"), names(x))
x$systems_mean <- rowMeans(x[, systems]); meth <- c("model", systems, "systems_mean")
w <- x$PA_act
anat <- map_dfr(meth, function(m) {
  e <- x[[m]] - x$actual; b <- weighted.mean(e, w)
  f <- lm(actual ~ p, data = data.frame(actual = x$actual, p = x[[m]]), weights = w)
  tibble(method = m, rmse = sqrt(weighted.mean(e^2, w)), bias = b, bias_sq_share = b^2 / weighted.mean(e^2, w),
         err_sd = sqrt(weighted.mean((e - b)^2, w)), slope_actual_on_proj = unname(coef(f)[2]),
         cor = cor(x[[m]], x$actual))
})
message("\n== 1. Error anatomy (PA-weighted) =="); print(anat, n = Inf)

message("\n== 2. Encompassing regressions: actual ~ projections (PA-weighted) ==")
for (fm in list(reformulate(c("model", systems), "actual"), actual ~ model + systems_mean)) {
  s <- summary(lm(fm, data = x, weights = PA_act)); print(fm); print(round(s$coefficients, 4))
}

grp <- function(label, key) {
  x %>% mutate(group = key) %>% group_by(group) %>%
    summarise(n = n(), across(all_of(meth), ~ sqrt(weighted.mean((.x - actual)^2, PA_act)), .names = "rmse_{.col}"),
              bias_model = weighted.mean(model - actual, PA_act), bias_systems = weighted.mean(systems_mean - actual, PA_act),
              .groups = "drop") %>%
    mutate(gap_vs_systems = rmse_model - rmse_systems_mean, by = label, .before = 1)
}
tabs <- bind_rows(
  grp("age", cut(x$age, c(0, 25, 28, 31, 34, 60))),
  grp("actual_pa", cut(x$PA_act, c(0, 350, 500, 600, 800))),
  grp("projected_level", cut(x$model, quantile(x$model, 0:4 / 4), include.lowest = TRUE)),
  grp("target", factor(x$target)))
message("\n== 3. RMSE by subgroup (gap_vs_systems > 0: the systems are better) ==")
print(tabs %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), n = Inf, width = Inf)
write_csv(anat, sprintf("output/gap_anatomy_%s.csv", comp)); write_csv(tabs, sprintf("output/gap_by_group_%s.csv", comp))
