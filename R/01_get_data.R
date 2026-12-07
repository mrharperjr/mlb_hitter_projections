# =============================================================================
# 01_get_data.R — pull FanGraphs leaderboards, Savant sprint speed, FG Guts
# =============================================================================

get_fg_season <- function(yr) {
  pull <- function(pos) {
    baseballr::fg_batter_leaders(
      startseason = as.character(yr), endseason = as.character(yr),
      qual = "0", pos = pos, pageitems = "10000"
    )
  }
  raw <- tryCatch(pull("np"), error = function(e) {
    message("  pos = 'np' failed for ", yr, " (", conditionMessage(e),
            "); retrying with pos = 'all' (pitchers included)")
    pull("all")
  })
  out <- standardize_fg(raw)
  out$season <- as.integer(yr)
  out
}

get_sprint <- function(yr) {
  raw <- tryCatch(
    baseballr::statcast_leaderboards(leaderboard = "sprint_speed", year = yr),
    error = function(e) {
      message("  sprint speed unavailable for ", yr, ": ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(raw) || nrow(raw) == 0) {
    return(tibble(season = integer(), mlbam_id = character(), sprint = numeric()))
  }
  tibble(
    season   = as.integer(yr),
    mlbam_id = as.character(get_col(raw, c("player_id", "playerid", "mlbam_id"))),
    sprint   = to_num(get_col(raw, c("sprint_speed", "hp_to_1b_sprint_speed")))
  ) %>% filter(!is.na(sprint)) %>% distinct(season, mlbam_id, .keep_all = TRUE)
}

get_guts <- function() {
  raw <- baseballr::fg_guts()
  g <- function(...) to_num(get_col(raw, c(...)))
  tibble(
    season     = as.integer(g("season", "Season")),
    lg_woba    = g("lg_woba", "wOBA"),
    woba_scale = g("woba_scale", "wOBAScale"),
    wbb  = g("wbb", "wBB"),  whbp = g("whbp", "wHBP"),
    w1b  = g("w1b", "w1B"),  w2b  = g("w2b", "w2B"),
    w3b  = g("w3b", "w3B"),  whr  = g("whr", "wHR"),
    lg_r_pa = g("lg_r_pa", "R/PA", "r_pa")
  )
}

# Returns list(d = player-season table, consts = league constants by season)
load_all_data <- function(seasons = 2015:2026, cache_dir = "data", refresh = FALSE) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  cached <- function(path, f) {
    if (!refresh && file.exists(path)) return(readRDS(path))
    x <- f()
    # Never cache an empty result (a failed pull), or later runs would reuse it
    if (!(is.data.frame(x) && nrow(x) == 0)) saveRDS(x, path)
    x
  }

  message("Pulling FanGraphs leaderboards...")
  fg <- map_dfr(seasons, function(yr) {
    cached(file.path(cache_dir, sprintf("fg_%d.rds", yr)), function() {
      message("  FanGraphs ", yr); Sys.sleep(1); get_fg_season(yr)
    })
  })

  message("Pulling Savant sprint speed...")
  sprint <- map_dfr(seasons, function(yr) {
    cached(file.path(cache_dir, sprintf("sprint_%d.rds", yr)), function() get_sprint(yr))
  })
  if (nrow(sprint) == 0) warning("No sprint speed data; the sprint feature will be flat.")

  message("Pulling FanGraphs Guts constants...")
  guts <- cached(file.path(cache_dir, "guts.rds"), get_guts)

  # League wRC/PA (non-pitchers) — the wRC+ denominator. FG computes it by
  # league (AL/NL); we use MLB-wide and let the implied park factor absorb it.
  league <- fg %>%
    filter(!is.na(wRC), PA > 0) %>%
    group_by(season) %>%
    summarise(lg_wrc_pa = sum(wRC) / sum(PA), .groups = "drop")
  consts <- guts %>% inner_join(league, by = "season") %>% arrange(season)

  d <- fg %>%
    left_join(sprint, by = c("season", "mlbam_id")) %>%
    derive_counts() %>%
    add_stat_columns() %>%
    left_join(consts, by = "season") %>%
    mutate(
      pf = implied_pf(wOBA, wRC_plus, lg_woba, woba_scale, lg_r_pa, lg_wrc_pa),
      pf = if_else(PA >= 50 & is.finite(pf), pmin(pmax(pf, 0.85), 1.20), 1)
    ) %>%
    select(-any_of(c("lg_woba", "woba_scale", "wbb", "whbp", "w1b", "w2b",
                     "w3b", "whr", "lg_r_pa", "lg_wrc_pa")))

  # Sanity check: implied park factors should sit near 1.00 with a small spread
  message("Implied park factor by season (PA >= 200):")
  print(d %>% filter(PA >= 200) %>% group_by(season) %>%
          summarise(mean_pf = mean(pf), sd_pf = sd(pf), n = n(), .groups = "drop"))

  # Sanity check: a feature with no data silently contributes nothing
  cov <- map_dbl(ALL_STATS, ~ mean(d[[paste0(.x, "_den")]][d$PA >= 100] > 0))
  names(cov) <- ALL_STATS
  message("Share of hitters (PA >= 100) with data, by feature:")
  print(round(cov, 2))
  low <- names(cov)[cov < 0.5]
  if (length(low)) {
    warning("Features mostly missing (they will contribute nothing): ",
            paste(low, collapse = ", "), call. = FALSE)
  }

  list(d = d, consts = consts)
}
