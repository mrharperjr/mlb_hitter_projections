# =============================================================================
# 08_milb.R — FanGraphs minor-league batting, one row per player x season x level
# =============================================================================
# Source: the FanGraphs minor-league leaderboard split by level
#   https://www.fangraphs.com/leaders/major-league?stats=bat&type=8&level=milb&groupby=player%2Clevel&qual=0&season=2026&season1=2026
# Two ways in, tried in this order:
#   1. data/milb/milb_<season>.csv   exported by hand with the page's "Export Data"
#      button (works for any season you export; takes priority when present)
#   2. the FanGraphs JSON endpoints behind that page (candidates below). These are
#      not documented, so if both fail the error says so and you fall back to (1).
# The parsed table is cached in data/milb_<season>.rds (never cached when empty).

MILB_LEVELS <- c("DSL", "CPX", "A", "A+", "AA", "AAA")   # low -> high

normalize_level <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("[[:space:]]", "", x)
  dplyr::case_when(
    x %in% c("DSL", "VSL")                         ~ "DSL",
    x %in% c("CPX", "FCL", "ACL", "RK", "R", "COMPLEX") ~ "CPX",
    x %in% c("A-", "SS", "A", "LOWA", "LA")        ~ "A",
    x %in% c("A+", "HA", "HIGHA")                  ~ "A+",
    x %in% c("AA", "DOUBLEA")                      ~ "AA",
    x %in% c("AAA", "TRIPLEA")                     ~ "AAA",
    TRUE                                           ~ x
  )
}

strip_html <- function(x) trimws(gsub("<[^>]+>", "", as.character(x)))

# Raw table (CSV export or JSON rows) -> tidy columns used by the rookie model
standardize_milb <- function(raw, season) {
  g    <- function(...) get_col(raw, c(...), required = FALSE)
  tibble(
    season   = as.integer(season),
    milb_id  = as.character(g("playerid", "PlayerId", "playerId", "IDfg", "minormasterid")),
    mlbam_id = as.character(g("xMLBAMID", "MLBAMID", "mlbamid", "mlbam_id")),
    name     = strip_html(g("PlayerName", "Name")),
    team     = strip_html(g("Team", "TeamName", "TeamNameAbb")),
    level    = normalize_level(g("Level", "level", "aLevel", "Lev", "Lg", "lg", "League", "TeamLevel")),
    age      = to_num(g("Age", "age")),
    G   = to_num(g("G")),  PA = to_num(g("PA")),  AB = to_num(g("AB")),
    HR  = to_num(g("HR")), SB = to_num(g("SB")),
    bb_pct = as_frac(g("BB_pct", "BB%")),
    k_pct  = as_frac(g("K_pct", "K%")),
    iso    = to_num(g("ISO")),   babip = to_num(g("BABIP")),
    avg    = to_num(g("AVG")),   obp   = to_num(g("OBP")),   slg = to_num(g("SLG")),
    woba   = to_num(g("wOBA")),  xwoba = to_num(g("xwOBA")),
    wrc_plus = to_num(g("wRC_plus", "wRC+"))
  ) %>%
    mutate(level = if_else(is.na(level) | level == "NA", "UNK", level)) %>%
    filter(!is.na(PA), PA > 0)
}

# Candidate JSON endpoints (undocumented; the first that returns rows wins)
milb_endpoints <- function(yr) {
  c(
    major = sprintf(paste0(
      "https://www.fangraphs.com/api/leaders/major-league/data?age=&pos=all&stats=bat&lg=all",
      "&qual=0&season=%d&season1=%d&startdate=&enddate=&month=0&hand=&team=0&pageitems=2000000000",
      "&pagenum=1&ind=0&rost=&players=0&type=8&level=milb&groupby=player%%2Clevel",
      "&postseason=&sortdir=default&sortstat=PA"), yr, yr),
    minor = sprintf(paste0(
      "https://www.fangraphs.com/api/leaders/minor-league/data?pos=all&level=0",
      "&lg=2,4,5,6,7,8,9,10,11,14,12,13,15,16,17,18,30,32&stats=bat&qual=0&type=0&team=",
      "&season=%d&seasonEnd=%d&org=&ind=0&splitTeam=false"), yr, yr)
  )
}

fetch_milb_json <- function(url) {
  if (!requireNamespace("httr", quietly = TRUE) || !requireNamespace("jsonlite", quietly = TRUE)) {
    stop("httr and jsonlite are needed for the web pull", call. = FALSE)
  }
  resp <- httr::GET(url, httr::user_agent("Mozilla/5.0 (research; mlb_hitter_projections)"),
                    httr::timeout(120))
  httr::stop_for_status(resp)
  js <- jsonlite::fromJSON(httr::content(resp, as = "text", encoding = "UTF-8"))
  dat <- if (is.data.frame(js)) js else js$data
  if (!is.data.frame(dat) || nrow(dat) == 0) stop("no rows in response", call. = FALSE)
  dat
}

get_milb_season <- function(yr, csv_dir = file.path("data", "milb")) {
  csv <- file.path(csv_dir, sprintf("milb_%d.csv", yr))
  if (file.exists(csv)) {
    message("  MiLB ", yr, ": reading ", csv)
    raw <- readr::read_csv(csv, show_col_types = FALSE,
                           col_types = readr::cols(.default = readr::col_character()))
    return(standardize_milb(raw, yr))
  }
  for (nm in names(milb_endpoints(yr))) {
    raw <- tryCatch(fetch_milb_json(milb_endpoints(yr)[[nm]]),
                    error = function(e) { message("  MiLB ", yr, " endpoint '", nm, "' failed: ",
                                                  conditionMessage(e)); NULL })
    if (!is.null(raw)) {
      message("  MiLB ", yr, ": endpoint '", nm, "' returned ", nrow(raw), " rows")
      if (yr == max(seq_len(1) * yr)) {
        message("  columns: ", paste(names(raw), collapse = ", "))
        dir.create("output", showWarnings = FALSE)
        saveRDS(raw, file.path("output", sprintf("milb_raw_%d.rds", yr)))
        utils::write.csv(utils::head(raw, 200), file.path("output", sprintf("milb_raw_head_%d.csv", yr)),
                         row.names = FALSE)
      }
      return(standardize_milb(raw, yr))
    }
  }
  warning("MiLB ", yr, ": web pull failed. Export the page to ", csv,
          " (Export Data button, same filters, season = ", yr, ").", call. = FALSE)
  tibble()
}

# The FanGraphs export has no age column. Fill it from the Chadwick register
# (season minus birth year, so it can be off by one around birthdays).
add_milb_age <- function(milb) {
  reg <- tryCatch(baseballr::chadwick_player_lu(), error = function(e) {
    warning("Chadwick register unavailable; MiLB age stays missing: ", conditionMessage(e), call. = FALSE)
    NULL
  })
  if (is.null(reg) || !all(c("key_mlbam", "birth_year") %in% names(reg))) return(milb)
  ids <- reg %>%
    transmute(mlbam_id = as.character(key_mlbam), birth_year = suppressWarnings(as.integer(birth_year))) %>%
    filter(!is.na(mlbam_id), !is.na(birth_year)) %>%
    distinct(mlbam_id, .keep_all = TRUE)
  milb %>%
    left_join(ids, by = "mlbam_id") %>%
    mutate(age = coalesce(age, as.numeric(season - birth_year))) %>%
    select(-birth_year)
}

load_milb <- function(seasons = 2015:2026, cache_dir = "data", refresh = FALSE) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  # No minor league season was played in 2020; FanGraphs returns MLB rows for that
  # year (level missing), which would be mistaken for minor league data.
  seasons <- setdiff(seasons, 2020L)
  out <- map_dfr(seasons, function(yr) {
    path <- file.path(cache_dir, sprintf("milb_%d.rds", yr))
    if (!refresh && file.exists(path)) return(readRDS(path))
    x <- get_milb_season(yr)
    if (nrow(x) > 0) saveRDS(x, path)
    Sys.sleep(1)
    x
  })
  if (nrow(out) == 0) stop("No minor-league data loaded.", call. = FALSE)
  add_milb_age(out)
}
