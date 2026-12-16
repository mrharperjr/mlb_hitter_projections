# =============================================================================
# 11_battracking.R — Baseball Savant bat tracking (swing speed, swing length, ...)
# =============================================================================
# Source: https://baseballsavant.mlb.com/leaderboard/bat-tracking  (batter view, one season)
# Two ways in, tried in this order:
#   1. data/battracking/bat_tracking_<season>.csv   (page's "Download CSV" button)
#   2. a web pull of the same leaderboard as CSV (the URL below is a best guess)
# Bat tracking exists from 2023 (partial season) and fully from 2024, so any model feature
# built from it has only a few seasons of training data.

BT_COLUMNS <- list(
  mlbam_id   = c("id", "player_id", "batter", "batter_id", "mlbam_id"),
  name       = c("name", "player_name", "last_name, first_name"),
  swings     = c("competitive_swings", "swings_competitive", "swings", "n_swings"),
  bat_speed  = c("avg_bat_speed", "avg_swing_speed", "bat_speed"),
  swing_len  = c("swing_length", "avg_swing_length"),
  sq_up      = c("squared_up_per_swing", "squared_up_swing", "squared_up_swing_rate"),
  blast      = c("blast_per_swing", "blast_swing", "blast_swing_rate"),
  fast_swing = c("hard_swing_rate", "fast_swing_rate", "fast_swing_pct")
)

standardize_bt <- function(raw, season) {
  out <- tibble(season = rep(as.integer(season), nrow(raw)))
  for (nm in names(BT_COLUMNS)) {
    v <- get_col(raw, BT_COLUMNS[[nm]], required = FALSE)
    out[[nm]] <- if (nm %in% c("mlbam_id", "name")) as.character(v) else to_num(v)
  }
  out %>% filter(!is.na(mlbam_id), mlbam_id != "NA", !is.na(bat_speed))
}

bt_url <- function(yr) sprintf(paste0(
  "https://baseballsavant.mlb.com/leaderboard/bat-tracking?attackZone=&batSide=&contactType=&count=",
  "&dateStart=&dateEnd=&gameType=&isHardHit=&minSwings=q&minGroupSwings=1&pitchHand=&pitchType=",
  "&playerName=&seasonStart=%d&seasonEnd=%d&team=&type=batter&csv=true"), yr, yr)

get_bt_season <- function(yr, csv_dir = file.path("data", "battracking")) {
  csv <- file.path(csv_dir, sprintf("bat_tracking_%d.csv", yr))
  raw <- NULL
  if (file.exists(csv)) {
    message("  Bat tracking ", yr, ": reading ", csv)
    raw <- readr::read_csv(csv, show_col_types = FALSE,
                           col_types = readr::cols(.default = readr::col_character()))
  } else {
    raw <- tryCatch(readr::read_csv(bt_url(yr), show_col_types = FALSE,
                                    col_types = readr::cols(.default = readr::col_character())),
                    error = function(e) { message("  Bat tracking ", yr, " web pull failed: ",
                                                  conditionMessage(e)); NULL })
  }
  if (is.null(raw) || nrow(raw) == 0) return(tibble())
  message("  Bat tracking ", yr, " columns: ", paste(names(raw), collapse = ", "))
  out <- standardize_bt(raw, yr)
  sp <- get_bt_swingpath(yr, csv_dir)
  if (nrow(sp) > 0) out <- out %>% left_join(sp, by = c("mlbam_id", "season"))
  out
}

# Optional second file: data/battracking/bat_tracking_swing_path_<season>.csv
# (swing tilt, attack angle/direction, ideal attack angle rate, intercept point, stance position).
# A hitter can appear once per batting side, so rows are combined with a swings-weighted mean.
get_bt_swingpath <- function(yr, csv_dir = file.path("data", "battracking")) {
  f <- file.path(csv_dir, sprintf("bat_tracking_swing_path_%d.csv", yr))
  if (!file.exists(f)) return(tibble())
  message("  Swing path ", yr, ": reading ", f)
  raw <- readr::read_csv(f, show_col_types = FALSE,
                         col_types = readr::cols(.default = readr::col_character()))
  num <- function(nm) to_num(get_col(raw, nm, required = FALSE))
  tibble(mlbam_id = as.character(get_col(raw, c("id", "player_id"), required = FALSE)),
         season = as.integer(yr),
         side = as.character(get_col(raw, "side", required = FALSE)),
         w = num("competitive_swings"),
         swing_tilt = num("swing_tilt"), attack_ang = num("attack_angle"),
         attack_dir = num("attack_direction"), ideal_aa = num("ideal_attack_angle_rate"),
         icpt_plate = num("avg_intercept_y_vs_plate"), icpt_batter = num("avg_intercept_y_vs_batter"),
         stance_y = num("avg_batter_y_position"), stance_x = num("avg_batter_x_position")) %>%
    filter(!is.na(mlbam_id)) %>%
    group_by(mlbam_id, season) %>%
    summarise(bats = if (n_distinct(side) > 1) "S" else first(side),
              across(c(swing_tilt, attack_ang, attack_dir, ideal_aa, icpt_plate, icpt_batter,
                       stance_y, stance_x), ~ weighted.mean(.x, pmax(w, 1), na.rm = TRUE)),
              .groups = "drop")
}

load_battracking <- function(seasons = 2023:2026, cache_dir = "data", refresh = FALSE) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  out <- map_dfr(seasons, function(yr) {
    path <- file.path(cache_dir, sprintf("bt_%d.rds", yr))
    if (!refresh && file.exists(path)) return(readRDS(path))
    x <- get_bt_season(yr)
    if (nrow(x) > 0) saveRDS(x, path)
    x
  })
  if (nrow(out) == 0) stop("No bat tracking data loaded. Put Savant CSV downloads in data/battracking/ ",
                           "as bat_tracking_<season>.csv.", call. = FALSE)
  out
}
