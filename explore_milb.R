# =============================================================================
# explore_milb.R — first look at the minor-league data and the rookie population
# =============================================================================
#   Rscript explore_milb.R        (after pull_milb.R, or let it load from data/)
# Answers, before any modeling:
#   1. Which columns/ids/levels came back, and how many PA per level and season?
#   2. How many MLB debutants (first MLB season with >= 100 PA) have a MiLB record
#      in the previous season, by season? (linking is by MLBAM id)
#   3. How do MiLB rates at each level carry into the next MLB season
#      (slope, intercept, correlation of MLB rate on MiLB rate)?
for (f in list.files("R", full.names = TRUE)) source(f)
dir.create("output", showWarnings = FALSE)
LAST <- as.integer(Sys.getenv("LAST_SEASON", "2026"))
MIN_MILB_PA <- 100; MIN_MLB_PA <- 100

milb <- load_milb(2015:LAST)
mlb  <- load_all_data(seasons = 2015:LAST)$d

message("\n== 1. Coverage ==")
print(milb %>% group_by(season, level) %>%
        summarise(players = n(), PA = sum(PA), mlbam_share = mean(!is.na(mlbam_id) & mlbam_id != "NA"),
                  age_share = mean(!is.na(age)), .groups = "drop"), n = 80)
miss <- c("k_pct", "bb_pct", "iso", "babip", "age", "mlbam_id")
message("Share of rows with each field present:")
print(round(sapply(miss, function(v) mean(!is.na(milb[[v]]) & milb[[v]] != "NA")), 3))

# ---- MLB rates (same definitions as the MiLB page) ----------------------------
mlb_r <- mlb %>% filter(PA >= MIN_MLB_PA, !is.na(mlbam_id)) %>%
  transmute(mlbam_id, season, mlb_pa = PA, age_mlb = age,
            mlb_k = SO / PA, mlb_bb = BB / PA,
            mlb_iso = (X2B + 2 * X3B + 3 * HR) / AB,
            mlb_babip = (X1B + X2B + X3B) / pmax(AB - SO - HR + coalesce(SF, 0), 1))

# ---- MiLB season line per player: dominant level, PA-weighted rates -------------
milb_p <- milb %>% filter(!is.na(mlbam_id), mlbam_id != "NA") %>%
  group_by(mlbam_id, season) %>%
  summarise(milb_pa = sum(PA), top_level = level[which.max(PA)],
            across(c(k_pct, bb_pct, iso, babip), ~ weighted.mean(.x, PA, na.rm = TRUE), .names = "milb_{.col}"),
            .groups = "drop")

message("\n== 2. MLB debutants and their MiLB history ==")
first_mlb <- mlb %>% filter(!is.na(mlbam_id), PA > 0) %>%
  group_by(mlbam_id) %>% summarise(debut = min(season), .groups = "drop")
deb <- mlb_r %>% inner_join(first_mlb, by = "mlbam_id") %>% filter(season == debut, season >= 2018) %>%
  left_join(milb_p %>% mutate(season = season + 1L), by = c("mlbam_id", "season"))
print(deb %>% group_by(season) %>%
        summarise(debutants = n(), with_prev_milb = sum(!is.na(milb_pa)),
                  share = round(mean(!is.na(milb_pa)), 2),
                  median_age = median(age_mlb, na.rm = TRUE), .groups = "drop"))
message("Debut = first MLB season in the data with >= ", MIN_MLB_PA, " PA, 2018 onward ",
        "(players with MLB time before 2015 can be misread as debutants in 2016-17).")

message("\n== 3. Carry-over from MiLB (season s) to MLB (season s+1) by level ==")
pairs <- milb_p %>% filter(milb_pa >= MIN_MILB_PA) %>% mutate(season = season + 1L) %>%
  inner_join(mlb_r, by = c("mlbam_id", "season"))
carry <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 15) return(tibble(n = sum(ok), slope = NA_real_, intercept = NA_real_, r = NA_real_))
  m <- lm(y[ok] ~ x[ok])
  tibble(n = sum(ok), slope = unname(coef(m)[2]), intercept = unname(coef(m)[1]), r = cor(x[ok], y[ok]))
}
res <- bind_rows(lapply(c("k", "bb", "iso", "babip"), function(s) {
  pairs %>% group_by(top_level) %>%
    group_modify(~ carry(.x[[paste0("milb_", if (s %in% c("k", "bb")) paste0(s, "_pct") else s)]],
                         .x[[paste0("mlb_", s)]])) %>%
    mutate(stat = s, .before = 1)
})) %>% mutate(top_level = factor(top_level, levels = MILB_LEVELS)) %>% arrange(stat, top_level)
print(res %>% mutate(across(c(slope, intercept, r), ~ round(.x, 3))), n = 40)
message("Read: slope near 1 and intercept near 0 = the MiLB rate carries over directly; ",
        "low slope / high intercept = heavy regression to the MLB mean. Early levels need ",
        "age and level in the model, not a raw rate.")
write_csv(res, "output/milb_carryover_by_level.csv")
write_csv(deb %>% select(season, mlbam_id, mlb_pa, age_mlb, milb_pa, top_level), "output/rookie_debutants.csv")
