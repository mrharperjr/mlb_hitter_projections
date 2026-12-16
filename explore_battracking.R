# Rscript explore_battracking.R — is bat tracking worth adding to the model?
# 1. coverage by season; 2. year-to-year stability of each metric;
# 3. does last season's bat speed / swing length add anything over last season's own
#    HR-per-contact and K% in predicting next season's?
for (f in list.files("R", full.names = TRUE)) source(f)
dir.create("output", showWarnings = FALSE)
LAST <- as.integer(Sys.getenv("LAST_SEASON", "2026"))
bt  <- load_battracking(2023:LAST)
mlb <- load_all_data(seasons = 2015:LAST)$d

message("\n== 1. Coverage ==")
print(bt %>% group_by(season) %>%
        summarise(players = n(), median_swings = median(swings, na.rm = TRUE),
                  across(c(bat_speed, swing_len, sq_up, blast), ~ mean(!is.na(.x)), .names = "has_{.col}"),
                  .groups = "drop"))

message("\n== 2. Year-to-year correlation (same hitters, consecutive seasons) ==")
pairs <- bt %>% inner_join(bt %>% mutate(season = season - 1L), by = c("mlbam_id", "season"),
                           suffix = c("", "_next"))
vars <- intersect(c("bat_speed", "swing_len", "sq_up", "blast", "fast_swing", "swing_tilt", "attack_ang", "attack_dir",
                         "ideal_aa", "icpt_plate", "icpt_batter", "stance_y", "stance_x"), names(bt))
stab <- map_dfr(vars, function(v) {
  ok <- is.finite(pairs[[v]]) & is.finite(pairs[[paste0(v, "_next")]])
  tibble(metric = v, n = sum(ok), r = cor(pairs[[v]][ok], pairs[[paste0(v, "_next")]][ok]))
})
print(stab)

message("\n== 3. Incremental value for next season's MLB outcomes ==")
m <- mlb %>% filter(PA >= 200, !is.na(mlbam_id)) %>%
  transmute(mlbam_id, season, hr_c = yhr / n_hr, k = yk / n_k, iso = (X2B + 2 * X3B + 3 * HR) / AB)
dat <- bt %>% filter(swings >= 100 | is.na(swings)) %>%
  inner_join(m, by = c("mlbam_id", "season")) %>%
  inner_join(m %>% mutate(season = season - 1L), by = c("mlbam_id", "season"), suffix = c("", "_next"))
inc <- function(y, base, extra) {
  f0 <- lm(reformulate(base, y), dat); f1 <- lm(reformulate(c(base, extra), y), dat)
  tibble(target = y, n = nobs(f1), r2_base = summary(f0)$r.squared, r2_with_bt = summary(f1)$r.squared)
}
ex <- intersect(c("bat_speed", "swing_len"), names(dat))
print(bind_rows(inc("hr_c_next", "hr_c", ex), inc("k_next", "k", ex), inc("iso_next", "iso", ex)))
message("Only 2023-26 exist, so these are a few hundred hitter pairs at best. Read the R2 gains ",
        "as a hint, not a verdict.")
sp <- intersect(c("swing_tilt", "attack_ang", "attack_dir", "ideal_aa", "icpt_plate", "stance_y", "stance_x"),
                names(dat))
if (length(sp) > 0) {
  dat <- dat %>% filter(if_all(all_of(sp), is.finite))
  message("\n== 4. Adding swing path / stance to bat speed + swing length (n = ", nrow(dat), ") ==")
  print(bind_rows(inc("hr_c_next", "hr_c", c(ex, sp)), inc("k_next", "k", c(ex, sp)),
                  inc("iso_next", "iso", c(ex, sp))))
}
write_csv(stab, "output/battracking_stability.csv")
