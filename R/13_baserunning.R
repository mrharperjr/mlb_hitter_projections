# =============================================================================
# 13_baserunning.R — hierarchical Bayesian projection of baserunning (FanGraphs BsR)
# =============================================================================
# Target: BsR per 600 PA in season t (BsR = UBR + wSB + wGDP, in runs). Gaussian brms model
#   bsr600 | se(se_obs, sigma = TRUE) ~ s(age) + [lagged, regressed features] + (1|season) + (1|player)
# se_obs = BSR_SE0 * sqrt(600 / PA): measurement noise of one season's BsR shrinks with PA
# (BSR_SE0 = runs per 600 PA, ASSUMED 2.5, a round number; sigma = TRUE adds the unexplained
# spread on top, so a wrong BSR_SE0 is absorbed rather than fatal).
# Features from seasons t-1..t-3 (LAG_WEIGHTS), each regressed toward the league mean:
#   bsr1   last season's BsR per 600 (regressed)       bsr  weighted 3-season BsR per 600
#   sbatt  SB + CS attempts per 600 PA                 sbpct  SB / (SB + CS)
#   sprint Statcast sprint speed (+ missing flag)      xbh  (2B+3B)/PA     tr  3B/PA
#   lpa    log weighted PA; age (smooth)
# The player effect lets persistent baserunning skill beyond the features accumulate
# (BSR_PLAYER_RE=false drops it).
BSR_SE0       <- as.numeric(Sys.getenv("BSR_SE0", "2.5"))
BSR_PLAYER_RE <- tolower(Sys.getenv("BSR_PLAYER_RE", "true")) == "true"
BSR_FEATS <- c("z_bsr1", "z_bsr", "z_sbatt", "z_sbpct", "z_sprint", "sprint_na", "z_xbh", "z_tr", "z_lpa")

bsr_prep <- function(d) {
  if (!all(c("BaseRunning", "SB", "CS") %in% names(d)) || all(is.na(d$BaseRunning)))
    stop("No BaseRunning/SB/CS in the data: delete data/fg_*.rds and re-pull (load_all_data does this automatically).",
         call. = FALSE)
  d %>% filter(!is.na(PA), PA > 0) %>%
    transmute(fg_id, name, mlbam_id, season, age, PA, bsr = BaseRunning, sb = coalesce(SB, 0), cs = coalesce(CS, 0),
              x2b = coalesce(X2B, 0), x3b = coalesce(X3B, 0), sprint)
}

bsr_priors <- function(d_hist) {
  p <- bsr_prep(d_hist)
  r <- p %>% filter(PA >= 100, !is.na(bsr)) %>% mutate(y = 600 * bsr / PA, nv = BSR_SE0^2 * 600 / PA)
  m <- weighted.mean(r$y, r$PA)
  tau2 <- max(weighted.mean((r$y - m)^2, r$PA) - weighted.mean(r$nv, r$PA), 0.25)
  list(m_bsr = m, k_bsr = BSR_SE0^2 / tau2,              # k in 600-PA units
       att_m = sum(p$sb + p$cs) / sum(p$PA) * 600, sbpct_m = sum(p$sb) / sum(p$sb + p$cs),
       xbh_m = sum(p$x2b + p$x3b) / sum(p$PA), tr_m = sum(p$x3b) / sum(p$PA),
       sprint_m = mean(p$sprint, na.rm = TRUE), tau_bsr = sqrt(tau2))
}

# targets: tibble(fg_id, target_season); uses seasons < target_season only
bsr_features <- function(d, targets, pri, weights = LAG_WEIGHTS) {
  nl <- length(weights)
  lagged <- targets %>% inner_join(bsr_prep(d), by = "fg_id", relationship = "many-to-many") %>%
    filter(season < target_season, season >= target_season - nl) %>%
    mutate(w = weights[target_season - season])
  meta <- lagged %>% group_by(fg_id, target_season) %>% slice_max(season, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(fg_id, target_season, name, mlbam_id, age = age + (target_season - season),
              bsr1 = (coalesce(bsr, 0) + pri$k_bsr * pri$m_bsr) / (if_else(is.na(bsr), 0, PA) / 600 + pri$k_bsr))
  sums <- lagged %>% group_by(fg_id, target_season) %>%
    summarise(wpa = sum(w * PA), wbsr = sum(w * coalesce(bsr, 0)), wpa_b = sum(w * PA * !is.na(bsr)),
              att = sum(w * (sb + cs)), sbw = sum(w * sb), xbh = sum(w * (x2b + x3b)), tr = sum(w * x3b),
              sprint = { ok <- !is.na(sprint); if (any(ok)) weighted.mean(sprint[ok], w[ok]) else NA_real_ },
              .groups = "drop")
  meta %>% inner_join(sums, by = c("fg_id", "target_season")) %>%
    mutate(bsr   = (wbsr + pri$k_bsr * pri$m_bsr) / (wpa_b / 600 + pri$k_bsr),
           sbatt = (att + 0.25 * pri$att_m) / (wpa / 600 + 0.25),
           sbpct = (sbw + 10 * pri$sbpct_m) / (att + 10),
           xbh   = (xbh + 300 * pri$xbh_m) / (wpa + 300),
           tr    = (tr + 300 * pri$tr_m) / (wpa + 300),
           sprint_na = as.numeric(is.na(sprint)),
           sprint = coalesce(sprint, pri$sprint_m),
           lpa = log1p(wpa)) %>%
    select(fg_id, target_season, name, mlbam_id, age, bsr1, bsr, sbatt, sbpct, sprint, sprint_na, xbh, tr, lpa)
}

bsr_scaler <- function(f) {
  v <- c("bsr1", "bsr", "sbatt", "sbpct", "sprint", "xbh", "tr", "lpa")
  tibble(var = v, mu = map_dbl(v, ~ mean(f[[.x]])), sd = map_dbl(v, ~ sd(f[[.x]])))
}
bsr_apply <- function(f, sc) {
  for (i in seq_len(nrow(sc))) f[[paste0("z_", sc$var[i])]] <- (f[[sc$var[i]]] - sc$mu[i]) / sc$sd[i]
  f
}

bsr_training <- function(d, origin, pri, first_target = 2016, min_pa = 50) {
  d_hist <- d %>% filter(season <= origin)
  tg <- d_hist %>% filter(season >= first_target, PA >= min_pa, !is.na(BaseRunning)) %>%
    transmute(fg_id, target_season = season, PA_t = PA, bsr_t = BaseRunning)
  f  <- bsr_features(d_hist, tg %>% select(fg_id, target_season), pri)
  sc <- bsr_scaler(f)
  tr <- bsr_apply(f, sc) %>% inner_join(tg, by = c("fg_id", "target_season")) %>%
    mutate(y600 = 600 * bsr_t / PA_t, se_obs = BSR_SE0 * sqrt(600 / PA_t),
           season_f = factor(target_season))
  message(sprintf("BaseRunning training rows: %d player-seasons, %d players; league sd of true talent about %.1f runs/600",
                  nrow(tr), n_distinct(tr$fg_id), pri$tau_bsr))
  list(data = tr, scaler = sc)
}

make_bsr_formula <- function() {
  rhs <- paste(c("s(age, k = 4)", BSR_FEATS, "(1 | season_f)", if (BSR_PLAYER_RE) "(1 | fg_id)"), collapse = " + ")
  brms::bf(as.formula(paste("y600 | se(se_obs, sigma = TRUE) ~", rhs)))
}
make_bsr_priors <- function() c(
  brms::set_prior("normal(0, 2)", class = "b"),
  brms::set_prior("exponential(1)", class = "sd"),
  brms::set_prior("exponential(1)", class = "sds"),
  brms::set_prior("exponential(1)", class = "sigma"))

fit_bsr_model <- function(train, chains = 4, iter = 1500, warmup = 750, threads = 1,
                          file = NULL, seed = 2027, ...) {
  brms::brm(make_bsr_formula(), data = train, family = gaussian(), prior = make_bsr_priors(),
            backend = "cmdstanr", chains = chains, cores = chains, threads = brms::threading(threads),
            iter = iter, warmup = warmup, init = 0, control = list(adapt_delta = 0.95),
            seed = seed, file = file, ...)
}

# Fit through origin, project origin + 1 for hitters with >= 50 PA in origin
run_bsr_origin <- function(dat, origin, ndraws = 1000, fit_args = list(), fit_dir = "fits") {
  d <- dat$d
  message("\n==== Baserunning: origin ", origin, " -> ", origin + 1, " ====")
  pri <- bsr_priors(d %>% filter(season <= origin))
  tr  <- bsr_training(d, origin, pri)
  dir.create(fit_dir, showWarnings = FALSE)
  fit <- do.call(fit_bsr_model, c(list(train = tr$data,
        file = file.path(fit_dir, paste0("bsr_fit_", if (BSR_PLAYER_RE) "pl_" else "nopl_", origin))), fit_args))
  message("Fixed effects (standardized features; runs per 600 PA per 1 sd):")
  fe <- as.data.frame(brms::fixef(fit)); print(round(fe, 3))
  write_csv(tibble::rownames_to_column(fe, "term"), sprintf("output/bsr_coef_%d.csv", origin))

  d_hist <- d %>% filter(season <= origin)
  tg <- d_hist %>% filter(season == origin, PA >= 50) %>% transmute(fg_id, target_season = origin + 1L)
  actual <- d %>% filter(season == origin + 1) %>% transmute(fg_id, PA_act = PA, bsr_act = BaseRunning)
  last <- d_hist %>% filter(season == origin) %>% transmute(fg_id, bsr_last600 = 600 * BaseRunning / PA)
  nd <- bsr_features(d_hist, tg, pri) %>% bsr_apply(tr$scaler) %>%
    left_join(actual, by = "fg_id") %>% left_join(last, by = "fg_id") %>%
    mutate(PA_act = coalesce(PA_act, 0), season_f = "NEW_SEASON",
           se_obs = BSR_SE0 * sqrt(600 / pmax(PA_act, 25)))
  nn <- min(ndraws, brms::ndraws(fit))
  set.seed(1)
  ep <- brms::posterior_epred(fit, newdata = nd, ndraws = nn, allow_new_levels = TRUE, sample_new_levels = "gaussian")
  pp <- brms::posterior_predict(fit, newdata = nd, ndraws = nn, allow_new_levels = TRUE, sample_new_levels = "gaussian")
  q <- function(m, p) apply(m, 2, quantile, probs = p, names = FALSE)
  out <- nd %>% transmute(fg_id, name, mlbam_id, age, origin = origin, target = origin + 1L, PA_act, bsr_act,
                          act600 = if_else(PA_act > 0, 600 * bsr_act / PA_act, NA_real_),
                          base_last = coalesce(bsr_last600, pri$m_bsr), base_reg = bsr, base_mean = pri$m_bsr,
                          bsr600 = colMeans(ep), bsr600_lo80 = q(ep, 0.1), bsr600_hi80 = q(ep, 0.9),
                          pred_lo50 = q(pp, 0.25), pred_hi50 = q(pp, 0.75), pred_lo80 = q(pp, 0.1),
                          pred_hi80 = q(pp, 0.9), pred_lo95 = q(pp, 0.025), pred_hi95 = q(pp, 0.975))
  attr(out, "draws") <- ep
  out
}

score_bsr <- function(res, by_target = TRUE, min_pa = 200) {
  r <- res %>% filter(PA_act >= min_pa, is.finite(act600))
  grp <- if (by_target) r %>% group_by(target) else r
  grp %>% summarise(
    n = n(),
    rmse_model = sqrt(weighted.mean((bsr600 - act600)^2, PA_act)),
    rmse_last = sqrt(weighted.mean((base_last - act600)^2, PA_act)),
    rmse_reg = sqrt(weighted.mean((base_reg - act600)^2, PA_act)),
    rmse_mean = sqrt(weighted.mean((base_mean - act600)^2, PA_act)),
    bias_model = weighted.mean(bsr600 - act600, PA_act), bias_reg = weighted.mean(base_reg - act600, PA_act),
    cor_model = cor(bsr600, act600), cor_last = cor(base_last, act600), cor_reg = cor(base_reg, act600),
    slope_model = cov(bsr600, act600) / var(bsr600),
    cover50 = mean(act600 >= pred_lo50 & act600 <= pred_hi50),
    cover80 = mean(act600 >= pred_lo80 & act600 <= pred_hi80),
    cover95 = mean(act600 >= pred_lo95 & act600 <= pred_hi95), .groups = "drop")
}
