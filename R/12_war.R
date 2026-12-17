# =============================================================================
# 12_war.R — playing time x rate projections -> counting stats and a batting WAR line
# =============================================================================
# For every hitter with >= 50 PA last season, combine
#   * PA draws from the playing-time model (10_playing_time.R), and
#   * expected-wOBA draws from the rate model (04_project.R),
# into draws of
#   wRAA = (wOBA - lg wOBA) / wOBA scale * PA
#   replacement runs = WAR_REPL_PER_600 * PA / 600
#   bat WAR = (wRAA + replacement runs) / runs per win
# ASSUMPTIONS (state them wherever the numbers are used):
#   * "Bat WAR" counts hitting only: no baserunning, defense or positional adjustment, so it
#     is NOT comparable with FanGraphs WAR (it is high for DHs/1B and low for SS/C relative
#     to a full WAR). Position data are not in the pipeline yet.
#   * Runs per win (WAR_RPW, default 10) and replacement level (WAR_REPL_RUNS, default 20
#     runs per 600 PA) are round numbers close to FanGraphs'; they shift the level, not
#     the ranking.
#   * The two models are fitted separately, so PA and wOBA draws are paired at random,
#     i.e. independent. (Playing time does depend on performance, and the PT model uses
#     last season's wRC+, which captures part of that link.)
#   * Intervals reflect talent and playing-time uncertainty, not batted-ball luck, so they
#     are narrower than a full predictive interval for an observed season.
WAR_RUNS_PER_WIN <- as.numeric(Sys.getenv("WAR_RPW", "10"))
WAR_REPL_PER_600 <- as.numeric(Sys.getenv("WAR_REPL_RUNS", "20"))

war_lines <- function(woba, pa, g) {
  wraa <- (woba - g$lg_woba) / g$woba_scale * pa
  list(wraa = wraa, war = (wraa + WAR_REPL_PER_600 * pa / 600) / WAR_RUNS_PER_WIN)
}

# pt: result of run_pt_origin() (carries the PA draws as attr "draws")
# proj: result of project_players() for the same origin (woba_draws: draws x players)
combine_pa_rates <- function(pt, proj, g) {
  pa_draws <- attr(pt, "draws")
  fid <- proj$summary$fg_id
  keep_pt <- which(pt$fg_id %in% fid)
  ix_rate <- match(pt$fg_id[keep_pt], fid)
  D <- min(nrow(pa_draws), nrow(proj$woba_draws))
  pa  <- pa_draws[seq_len(D), keep_pt, drop = FALSE]
  wo  <- proj$woba_draws[seq_len(D), ix_rate, drop = FALSE]
  L   <- war_lines(wo, pa, g)
  q   <- function(m, p) apply(m, 2, quantile, probs = p, names = FALSE)
  pt[keep_pt, ] %>%
    select(fg_id, name, age, pa1, base_last, base_w, pa_act, any_of("target")) %>%
    mutate(woba_med = proj$summary$woba_med[ix_rate],
           wrc_med  = proj$summary$wrc_med[ix_rate],
           pa_mean  = colMeans(pa),
           wraa_mean = colMeans(L$wraa), wraa_lo80 = q(L$wraa, 0.1), wraa_hi80 = q(L$wraa, 0.9),
           war_mean  = colMeans(L$war),  war_med = q(L$war, 0.5),
           war_lo80  = q(L$war, 0.1),    war_hi80 = q(L$war, 0.9))
}

# Backtest comparison: realised bat WAR in the target season (constants of THAT season)
# against projected, last-year-repeated and regressed-rate x weighted-PA baselines.
war_backtest_origin <- function(dat, origin, pt, proj, g_origin) {
  d <- dat$d
  g_t <- get_consts(dat$consts, origin + 1)
  out <- combine_pa_rates(pt, proj, g_origin) %>% mutate(origin = origin, target = origin + 1)
  actual <- d %>% filter(season == origin + 1) %>% select(fg_id, woba_act = wOBA, pa_target = PA)
  last <- d %>% filter(season == origin) %>% select(fg_id, woba1 = wOBA, pa_last = PA)
  mar <- marcel_woba(d, origin, out$fg_id, g_origin)
  out <- out %>% left_join(actual, by = "fg_id") %>% left_join(last, by = "fg_id") %>%
    left_join(mar, by = "fg_id") %>%
    mutate(pa_target = coalesce(pa_target, 0),
           wraa_act = if_else(pa_target > 0, (woba_act - g_t$lg_woba) / g_t$woba_scale * pa_target, 0),
           war_act  = (wraa_act + WAR_REPL_PER_600 * pa_target / 600) / WAR_RUNS_PER_WIN,
           war_last   = war_lines(woba1, base_last, g_origin)$war,
           war_marcel = war_lines(marcel_woba, base_w, g_origin)$war)
  out
}

score_war <- function(res, by_target = TRUE, min_pa_target = 0) {
  r <- res %>% filter(pa_target >= min_pa_target, is.finite(war_last), is.finite(war_marcel))
  grp <- if (by_target) r %>% group_by(target) else r
  m <- function(x) sqrt(mean(x^2))
  grp %>% summarise(
    n = n(),
    rmse_model = m(war_mean - war_act), rmse_last = m(war_last - war_act),
    rmse_marcel = m(war_marcel - war_act),
    mae_model = mean(abs(war_mean - war_act)), mae_last = mean(abs(war_last - war_act)),
    mae_marcel = mean(abs(war_marcel - war_act)),
    bias_model = mean(war_mean - war_act), bias_last = mean(war_last - war_act),
    bias_marcel = mean(war_marcel - war_act),
    cor_model = cor(war_mean, war_act), cor_last = cor(war_last, war_act),
    cor_marcel = cor(war_marcel, war_act),
    spearman_model = cor(war_mean, war_act, method = "spearman"),
    spearman_marcel = cor(war_marcel, war_act, method = "spearman"),
    rmse_pa_model = m(pa_mean - pa_target), rmse_pa_w = m(base_w - pa_target),
    cover80_war = mean(war_act >= war_lo80 & war_act <= war_hi80),
    .groups = "drop")
}

run_war_origin <- function(dat, origin, ndraws = 1000, fit_args = list(), fit_dir = "fits") {
  d <- dat$d
  message("\n==== Bat WAR: origin ", origin, " -> ", origin + 1, " ====")
  pt <- run_pt_origin(dat, origin, ndraws = ndraws, fit_args = fit_args, fit_dir = fit_dir)

  priors <- estimate_priors(d %>% filter(season <= origin))
  tr     <- make_training(d, origin, priors, 2016)
  dir.create(fit_dir, showWarnings = FALSE)
  fit <- do.call(fit_model, c(list(train = tr$data,
                                   file = file.path(fit_dir, paste0("fit_", origin, "_", fit_tag()))),
                              fit_args))
  nd <- make_newdata(d, origin, priors, tr$scaler)
  g  <- get_consts(dat$consts, origin)
  proj <- project_players(fit, nd, g, pf = rep(1, nrow(nd)), n_sim = NULL, ndraws = ndraws)
  res <- war_backtest_origin(dat, origin, pt, proj, g)
  message(sprintf("Hitters with a PA projection and a rate projection: %d of %d", nrow(res), nrow(pt)))
  res
}
