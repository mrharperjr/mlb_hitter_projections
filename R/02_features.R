# =============================================================================
# 02_features.R — empirical-Bayes shrinkage and lagged, regressed features
# =============================================================================
#
# For a target season t, every feature is a weighted, regressed rate built only
# from seasons t-1, t-2, t-3 (weights LAG_WEIGHTS):
#
#     rate = (sum_j w_j * num_j + k * m) / (sum_j w_j * den_j + k)
#
# m is the league mean and k the prior strength (in denominator units). k is
# estimated per stat with a beta-binomial method of moments, so each skill
# regresses at its own data-driven rate (e.g., K% little, BABIP a lot).

estimate_priors <- function(d, min_den = 30, ev_sd = 15, k_sprint = 0.5) {
  prop <- map_dfr(PROP_STATS, function(s) {
    num <- d[[paste0(s, "_num")]]
    den <- d[[paste0(s, "_den")]]
    ok  <- den >= min_den
    num <- num[ok]; den <- den[ok]
    p   <- num / den
    m   <- sum(num) / sum(den)
    v_obs   <- sum(den * (p - m)^2) / sum(den)          # denominator-weighted
    v_noise <- m * (1 - m) * length(den) / sum(den)     # expected binomial noise
    tau2    <- max(v_obs - v_noise, 1e-8)               # true-talent variance
    tibble(stat = s, m = m, k = min(max(m * (1 - m) / tau2 - 1, 1), 1e5))
  })

  # Exit velocity: normal-normal analogue; per-BBE sd of EV assumed ~15 mph
  ok   <- d$ev_den >= min_den
  m_ev <- sum(d$ev_num[ok]) / sum(d$ev_den[ok])
  p    <- d$ev_num[ok] / d$ev_den[ok]
  v_obs   <- sum(d$ev_den[ok] * (p - m_ev)^2) / sum(d$ev_den[ok])
  v_noise <- ev_sd^2 * sum(ok) / sum(d$ev_den[ok])
  k_ev    <- ev_sd^2 / max(v_obs - v_noise, 1e-6)

  # Sprint speed is already a reliable season-level measure: light regression
  m_sp <- sum(d$sprint_num) / sum(d$sprint_den)
  if (!is.finite(m_sp)) m_sp <- 27

  bind_rows(prop, tibble(stat = c("ev", "sprint"), m = c(m_ev, m_sp),
                         k = c(k_ev, k_sprint)))
}

# targets: tibble(fg_id, target_season). Uses only seasons < target_season.
build_features <- function(d, targets, priors, weights = LAG_WEIGHTS) {
  nl <- length(weights)
  lagged <- targets %>%
    inner_join(d, by = "fg_id", relationship = "many-to-many") %>%
    filter(season < target_season, season >= target_season - nl) %>%
    mutate(w = weights[target_season - season])

  meta <- lagged %>%
    group_by(fg_id, target_season) %>%
    slice_max(season, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(fg_id, target_season, name, mlbam_id,
              last_season = season,
              age = age + (target_season - season),
              pf_last = pf)

  stat_cols <- c(paste0(ALL_STATS, "_num"), paste0(ALL_STATS, "_den"))
  sums <- lagged %>%
    group_by(fg_id, target_season) %>%
    summarise(across(all_of(stat_cols), ~ sum(w * .x)),
              w_pa = sum(w * PA), .groups = "drop")

  out <- meta %>% inner_join(sums, by = c("fg_id", "target_season"))
  for (s in ALL_STATS) {
    m <- priors$m[priors$stat == s]
    k <- priors$k[priors$stat == s]
    r <- (out[[paste0(s, "_num")]] + k * m) / (out[[paste0(s, "_den")]] + k)
    out[[paste0("r_", s)]] <- r
    out[[paste0("x_", s)]] <- if (s %in% PROP_STATS) {
      qlogis(pmin(pmax(r, 1e-4), 1 - 1e-4))
    } else r
  }
  out %>%
    mutate(x_lpa = log1p(w_pa),
           post2023 = as.integer(target_season >= 2023)) %>%
    select(-all_of(stat_cols))
}

fit_scaler <- function(df) {
  xs <- grep("^x_", names(df), value = TRUE)
  tibble(var = xs,
         mu = map_dbl(xs, ~ mean(df[[.x]], na.rm = TRUE)),
         sd = map_dbl(xs, ~ sd(df[[.x]], na.rm = TRUE)))
}

apply_scaler <- function(df, scaler) {
  for (i in seq_len(nrow(scaler))) {
    v  <- scaler$var[i]
    sd <- if (is.finite(scaler$sd[i]) && scaler$sd[i] > 0) scaler$sd[i] else 1
    df[[sub("^x_", "z_", v)]] <- (df[[v]] - scaler$mu[i]) / sd
  }
  df
}

# Training rows: every player-season with PA >= min_pa in [first_target, origin]
# that has at least one prior MLB season to build features from.
make_training <- function(d, origin, priors, first_target = 2016, min_pa = 50) {
  d_hist <- d %>% filter(season <= origin)
  targets <- d_hist %>%
    filter(season >= first_target, PA >= min_pa) %>%
    transmute(fg_id, target_season = season)

  feats  <- build_features(d_hist, targets, priors)
  scaler <- fit_scaler(feats)

  train <- feats %>%
    apply_scaler(scaler) %>%
    inner_join(d_hist %>% select(fg_id, season, PA, all_of(TARGET_COLS)),
               by = c("fg_id", "target_season" = "season")) %>%
    filter(n_hr > 0, n_hit > 0, n_xbh > 0) %>%
    mutate(season_f = factor(target_season),
           sub_tr = n_tr > 0)

  message(sprintf("Training rows: %d player-seasons, %d players, targets %d-%d",
                  nrow(train), n_distinct(train$fg_id), first_target, origin))
  list(data = train, scaler = scaler)
}

# Projection rows for season origin + 1: anyone who batted in origin or origin-1.
# The season effect is set to the latest observed season (random-walk assumption).
make_newdata <- function(d, origin, priors, scaler) {
  d_hist <- d %>% filter(season <= origin)
  targets <- d_hist %>%
    filter(season %in% c(origin, origin - 1)) %>%
    distinct(fg_id) %>%
    mutate(target_season = origin + 1L)

  build_features(d_hist, targets, priors) %>%
    apply_scaler(scaler) %>%
    mutate(season_f = as.character(origin))
}
