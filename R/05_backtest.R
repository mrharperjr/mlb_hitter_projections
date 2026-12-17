# =============================================================================
# 05_backtest.R — Marcel baseline + rolling-origin backtest
# =============================================================================

# Marcel-style wOBA: 5/4/3 weights, 1200 weighted PA of league average,
# Marcel age adjustment on the positive events.
marcel_woba <- function(d, origin, players, g, weights = c(5, 4, 3), reg = 1200) {
  ev <- c("ubb", "HBP", "X1B", "X2B", "X3B", "HR")
  lg <- d %>% filter(season == origin) %>%
    summarise(across(all_of(ev), ~ sum(.x) / sum(n)))

  agg <- d %>%
    filter(fg_id %in% players, season <= origin, season > origin - length(weights)) %>%
    mutate(w = weights[origin - season + 1]) %>%
    group_by(fg_id) %>%
    summarise(age_proj = age[which.max(season)] + (origin + 1 - max(season)),
              wn = sum(w * n),
              across(all_of(ev), ~ sum(w * .x)),
              .groups = "drop")

  age_adj <- with(agg, ifelse(age_proj < 29, (29 - age_proj) * 0.006,
                                             (29 - age_proj) * 0.003))
  rate <- function(e) (agg[[e]] + reg * lg[[e]]) / (agg$wn + reg) * (1 + age_adj)

  r <- list(BB = rate("ubb"), HBP = rate("HBP"), S1 = rate("X1B"),
            D2 = rate("X2B"), T3 = rate("X3B"), HR = rate("HR"))
  tibble(fg_id = agg$fg_id, marcel_woba = woba_from_rates(r, g))
}

run_one_origin <- function(dat, origin, first_target = 2016, min_eval_pa = 200,
                           ndraws = 1000, fit_args = list(), fit_dir = "fits") {
  d <- dat$d
  message("\n==== Origin ", origin, " -> projecting ", origin + 1, " ====")
  priors <- estimate_priors(d %>% filter(season <= origin))
  tr     <- make_training(d, origin, priors, first_target)

  dir.create(fit_dir, showWarnings = FALSE)
  fit <- do.call(fit_model, c(list(train = tr$data,
                                   file = file.path(fit_dir, paste0("fit_", origin, "_", fit_tag()))),
                              fit_args))

  export_fit_diagnostics(fit, origin)   # aging curves, phi, divergences -> output/

  actual <- d %>%
    filter(season == origin + 1, PA >= min_eval_pa, !is.na(wRC_plus)) %>%
    transmute(fg_id, PA_act = PA, n_act = n, ibb_act = coalesce(IBB, 0), wrc_act = wRC_plus, pf_act = pf,
              # actual components, on the same denominators as the projections
              k_act = SO / n, bb_act = ubb / n, hr600_act = 600 * HR / n,
              babip_act = yhit / n_hit)

  nd <- make_newdata(d, origin, priors, tr$scaler) %>%
    inner_join(actual, by = "fg_id")

  g <- get_consts(dat$consts, origin)
  # Evaluate conditional on the park the player actually played in
  proj <- project_players(fit, nd, g, pf = nd$pf_act, n_sim = nd$n_act, ndraws = ndraws)

  crps <- map_dbl(seq_len(nrow(nd)), ~ crps_sample(proj$pred_wrc_draws[, .x], nd$wrc_act[.x]))

  marcel <- marcel_woba(d, origin, nd$fg_id, g) %>%
    left_join(nd %>% select(fg_id, pf_act), by = "fg_id") %>%
    mutate(marcel_wrc = wrc_plus_from_woba(marcel_woba, pf_act, g)) %>%
    select(fg_id, marcel_wrc)

  # Component baselines: regressed 3-season weighted rates from the same lagged
  # features, converted to the unconditional per-n scale used by the projections
  base <- nd %>%
    transmute(fg_id,
              base_k     = (1 - r_hbp) * r_k,
              base_bb    = (1 - r_hbp) * (1 - r_k) * r_bb,
              base_hr600 = 600 * (1 - r_hbp) * (1 - r_k) * (1 - r_bb) * r_hr,
              base_babip = r_hit)

  proj$summary %>%
    mutate(origin = origin, target = origin + 1, design = design_tag(),
           PA_act = nd$PA_act, n_act = nd$n_act, ibb_act = nd$ibb_act, wrc_act = nd$wrc_act, crps = crps,
           k_act = nd$k_act, bb_act = nd$bb_act,
           hr600_act = nd$hr600_act, babip_act = nd$babip_act) %>%
    left_join(marcel, by = "fg_id") %>%
    left_join(base, by = "fg_id")
}

run_backtest <- function(dat, origins = 2021:2025, ...) {
  map_dfr(origins, ~ run_one_origin(dat, .x, ...))
}

score_backtest <- function(res, by_origin = TRUE) {
  # Score each model design separately (design column), by target year if asked
  keys <- intersect(c("design", if (by_origin) "target"), names(res))
  grp  <- if (length(keys)) res %>% group_by(across(all_of(keys))) else res
  grp %>%
    summarise(
      n_players    = n(),
      rmse_model   = sqrt(weighted.mean((wrc_med - wrc_act)^2, PA_act)),
      rmse_marcel  = sqrt(weighted.mean((marcel_wrc - wrc_act)^2, PA_act)),
      mae_model    = weighted.mean(abs(wrc_med - wrc_act), PA_act),
      mae_marcel   = weighted.mean(abs(marcel_wrc - wrc_act), PA_act),
      bias_model   = weighted.mean(wrc_med - wrc_act, PA_act),
      bias_marcel  = weighted.mean(marcel_wrc - wrc_act, PA_act),
      # slope of actual on projected: 1 = right spread, < 1 = projections too spread out
      slope_model  = cov(wrc_med, wrc_act) / var(wrc_med),
      slope_marcel = cov(marcel_wrc, wrc_act) / var(marcel_wrc),
      cor_model    = cor(wrc_med, wrc_act),
      cor_marcel   = cor(marcel_wrc, wrc_act),
      cover50      = mean(wrc_act >= pred_lo50 & wrc_act <= pred_hi50),
      cover80      = mean(wrc_act >= pred_lo80 & wrc_act <= pred_hi80),
      cover95      = mean(wrc_act >= pred_lo95 & wrc_act <= pred_hi95),
      crps_model   = weighted.mean(crps, PA_act),
      crps_marcel  = weighted.mean(abs(marcel_wrc - wrc_act), PA_act), # point forecast: CRPS = MAE
      .groups = "drop"
    )
}
