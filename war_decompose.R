# Rscript war_decompose.R — how much of the bat WAR error is playing time vs. rates?
# Reads output/war_players.csv (combine_war.R) and the league constants cached in data/.
#   rate error:  projected wOBA x ACTUAL PA     vs actual WAR   (playing time known)
#   PA error:    ACTUAL wOBA (projected if no PA) x projected PA   vs actual WAR  (rates known)
# Squared errors do not add exactly (the two errors interact), so shares are indicative.
for (f in list.files("R", full.names = TRUE)) source(f)
res <- readr::read_csv("output/war_players.csv", show_col_types = FALSE,
                       col_types = readr::cols(fg_id = readr::col_character(), .default = readr::col_guess()))
dat <- load_all_data(seasons = 2015:as.integer(Sys.getenv("LAST_SEASON", "2026")))
# group_modify() drops the grouping column from .x and passes it separately as .y
one <- function(x, key) {
  g0 <- get_consts(dat$consts, key$origin); g1 <- get_consts(dat$consts, key$origin + 1)
  x %>% mutate(
    war_rate_only = war_lines(woba_med, pa_target, g0)$war,
    war_pa_only   = war_lines(coalesce(woba_act, woba_med), pa_mean, g1)$war)
}
x <- res %>% group_by(origin) %>% group_modify(~ one(.x, .y)) %>% ungroup()
m <- function(v) sqrt(mean((v - x$war_act)^2))
out <- tibble(
  piece = c("full model", "rate error only (PA known)", "PA error only (rates known)"),
  rmse = c(m(x$war_mean), m(x$war_rate_only), m(x$war_pa_only)))
out$share_of_mse <- out$rmse^2 / out$rmse[1]^2
print(out); write_csv(out, "output/war_error_decomposition.csv")
