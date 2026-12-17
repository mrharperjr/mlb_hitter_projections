# =============================================================================
# 10_playing_time.R — plate-appearance (playing time) model
# (Default family is now a zero-inflated beta on PA/800: bounded, so no impossible 750+ PA tail.
#  Set PT_FAMILY=lognormal for the original hurdle-lognormal.)
# =============================================================================
# Projects PA in season t for every hitter who had >= 50 PA in season t-1, using
# only data through t-1. A hurdle-lognormal model (brms):
#   * hu    : probability of NO MLB plate appearance in season t (demoted, injured,
#             released, retired). Players with no row in the FanGraphs table count as 0.
#   * mu    : log PA given any PA at all
#   * sigma : spread of log PA, allowed to differ for regulars and part-timers
# Predictors: log PA in the last three seasons (2020 scaled up to a 162-game pace),
# last-season hitting (regressed wRC+, because teams keep hitters who hit), a smooth age
# curve, and a season effect (a fresh draw at projection time: league-wide PA swings
# like injuries and roster rules are not predictable a year ahead).
# Population limits: only hitters with a prior-season MLB record, no depth-chart, contract
# or injury information. That is the ceiling on accuracy until richer data is added.

PT_MIN_PRIOR_PA <- 50
PT_SHORT_2020   <- 162 / 60          # 2020 was a 60-game season
PT_MAX          <- 800               # PA ceiling for the bounded (beta) family
PT_FAMILY       <- Sys.getenv("PT_FAMILY", "beta")   # "beta" (default) or "lognormal"

pt_features <- function(d, origin = NULL, first_target = 2016) {
  d1 <- d %>%
    transmute(fg_id, name, season, age,
              pa_eff = PA * if_else(season == 2020, PT_SHORT_2020, 1),
              pa_raw = PA, wrc = wRC_plus)
  lag <- function(j) d1 %>% transmute(fg_id, target_season = season + j,
                                       !!paste0("pa", j) := pa_eff)
  base <- d1 %>% filter(pa_eff >= PT_MIN_PRIOR_PA) %>%
    transmute(fg_id, name, target_season = season + 1, age = age + 1,
              pa1 = pa_eff, wrc1 = wrc)
  out <- base %>%
    left_join(lag(2), by = c("fg_id", "target_season")) %>%
    left_join(lag(3), by = c("fg_id", "target_season")) %>%
    left_join(d1 %>% transmute(fg_id, target_season = season, pa_act = pa_raw),
              by = c("fg_id", "target_season")) %>%
    mutate(across(c(pa2, pa3, pa_act), ~ coalesce(.x, 0)),
           wrc1 = coalesce(wrc1, 100),
           lpa1 = log1p(pa1) - 5, lpa2 = log1p(pa2) - 5, lpa3 = log1p(pa3) - 5,
           perf = (pmin(pmax(wrc1, 0), 220) - 100) / 50 * pa1 / (pa1 + 150),
           pa_frac = pmin(pa_act, PT_MAX - 1) / PT_MAX,
           season_f = factor(target_season),
           base_last = pa1, base_w = (3 * pa1 + 2 * pa2 + pa3) / 6) %>%
    filter(target_season >= first_target)
  if (!is.null(origin)) out <- out %>% filter(target_season <= origin + 1)
  out
}

make_pt_formula <- function(family = PT_FAMILY) {
  rhs <- "s(age, k = 4) + lpa1 + lpa2 + lpa3 + perf"
  if (family == "lognormal") {
    return(brms::bf(as.formula(paste("pa_act ~", rhs, "+ (1 | season_f)")),
                    hu    = as.formula(paste("~", rhs)),
                    sigma = ~ lpa1,
                    family = brms::hurdle_lognormal()))
  }
  # Bounded: PA / PT_MAX ~ zero-inflated beta. zi = P(no PA); phi (precision) varies with workload.
  # Mean: last season's workload enters as a smooth (the linear version over-projected
  # mid-range hitters and under-projected full-timers: regression toward the middle).
  rhs_mu <- if (Sys.getenv("PT_NONLIN", "true") == "true")
    "s(age, k = 4) + s(lpa1, k = 4) + lpa2 + lpa3 + perf" else rhs
  brms::bf(as.formula(paste("pa_frac ~", rhs_mu, "+ (1 | season_f)")),
           zi  = as.formula(paste("~", rhs)),
           phi = ~ lpa1,
           family = brms::zero_inflated_beta())
}

fit_pt_model <- function(train, chains = 4, iter = 1500, warmup = 750, threads = 1,
                         adapt_delta = 0.95, file = NULL, seed = 2027, ...) {
  brms::brm(make_pt_formula(), data = train, backend = "cmdstanr",
            chains = chains, cores = chains, threads = brms::threading(threads),
            iter = iter, warmup = warmup, init = 0,
            control = list(adapt_delta = adapt_delta), seed = seed, file = file, ...)
}

# Fit through `origin` (targets up to origin, 2020 excluded), project origin + 1.
run_pt_origin <- function(dat, origin, ndraws = 1000, fit_args = list(), fit_dir = "fits") {
  d <- dat$d
  message("\n==== Playing time: origin ", origin, " -> ", origin + 1, " ====")
  all  <- pt_features(d)
  train <- all %>% filter(target_season <= origin, target_season != 2020)
  test  <- all %>% filter(target_season == origin + 1)
  message(sprintf("Training rows: %d; projecting %d hitters", nrow(train), nrow(test)))
  # Data checks: the hitter table should hold every hitter with a PA, and a player with
  # pa_act == 0 should be absent from it in the target season.
  in_target <- d$fg_id[d$season == origin + 1]
  zero <- test$pa_act == 0
  message(sprintf(paste0("Check, season %d: table has %d hitters (%d with >= 50 PA); %d players had >= 50 PA in %d; ",
                         "%.1f%% of them have no PA in %d, and %d of those ARE in the %d table (should be 0)"),
                  origin + 1, length(in_target), sum(d$PA[d$season == origin + 1] >= 50),
                  nrow(test), origin, 100 * mean(zero), origin + 1,
                  sum(test$fg_id[zero] %in% in_target), origin + 1))
  message("Hitters per season in the table:")
  print(d %>% count(season, name = "hitters"), n = Inf)

  dir.create(fit_dir, showWarnings = FALSE)
  fit <- do.call(fit_pt_model, c(list(train = train,
                                      file = file.path(fit_dir, paste0("pt_fit_", PT_FAMILY, Sys.getenv("PT_NONLIN", "true"), "_", origin))), fit_args))

  nd <- test %>% mutate(season_f = "NEW_SEASON")
  set.seed(1)
  draws <- brms::posterior_predict(fit, newdata = nd, ndraws = min(ndraws, brms::ndraws(fit)),
                                   allow_new_levels = TRUE, sample_new_levels = "gaussian")
  if (PT_FAMILY != "lognormal") draws <- draws * PT_MAX     # back to plate appearances
  q <- function(p) apply(draws, 2, quantile, probs = p, names = FALSE)
  out <- test %>%
    mutate(origin = origin, target = origin + 1,
           pa_mean = colMeans(draws), pa_med = q(0.5),
           lo50 = q(0.25), hi50 = q(0.75), lo80 = q(0.1), hi80 = q(0.9),
           lo95 = q(0.025), hi95 = q(0.975),
           p_ge200 = colMeans(draws >= 200), p_ge400 = colMeans(draws >= 400),
           p_zero = colMeans(draws == 0)) %>%
    select(-season_f)
  attr(out, "draws") <- draws      # draws x hitters (same row order), for the WAR step
  out
}

score_pt <- function(res, by_target = TRUE, min_prior_pa = 0) {
  r <- res %>% filter(pa1 >= min_prior_pa)
  grp <- if (by_target) r %>% group_by(target) else r
  brier <- function(p, y) mean((p - y)^2)
  grp %>%
    summarise(
      n = n(),
      rmse_model = sqrt(mean((pa_mean - pa_act)^2)),
      rmse_last  = sqrt(mean((base_last - pa_act)^2)),
      rmse_w     = sqrt(mean((base_w - pa_act)^2)),
      mae_model  = mean(abs(pa_mean - pa_act)),
      mae_last   = mean(abs(base_last - pa_act)),
      mae_w      = mean(abs(base_w - pa_act)),
      bias_model = mean(pa_mean - pa_act), bias_w = mean(base_w - pa_act),
      cover50 = mean(pa_act >= lo50 & pa_act <= hi50),
      cover80 = mean(pa_act >= lo80 & pa_act <= hi80),
      cover95 = mean(pa_act >= lo95 & pa_act <= hi95),
      brier_200 = brier(p_ge200, pa_act >= 200), brier_200_const = brier(mean(pa_act >= 200), pa_act >= 200),
      brier_400 = brier(p_ge400, pa_act >= 400), brier_400_const = brier(mean(pa_act >= 400), pa_act >= 400),
      actual_ge200 = mean(pa_act >= 200), pred_ge200 = mean(p_ge200),
      actual_zero = mean(pa_act == 0), pred_zero = mean(p_zero),
      .groups = "drop")
}
