# =============================================================================
# 09_rookie.R — debut-season (rookie) model built on minor league performance
# =============================================================================
# Population: MLB debutants (first MLB season in the data, 2018 on, >= 30 PA).
# Outcomes: the same 7-step PA chain as the main model, so the same simulation and
# wRC+ conversion apply. Predictors come from the latest minor league season in the
# two years before the debut (2020 has none, so 2021 debutants fall back to 2019):
#   * level-adjusted, regressed rates (K%, BB%, HR/PA, BABIP, ISO): each level-season
#     rate is regressed toward that level's league mean, then expressed as a logit
#     (or ISO) difference from that mean, PA-weighted across levels
#   * average level reached (0 = DSL ... 5 = AAA), age, log minor league PA, a flag
#     for "no minor league record" (e.g. players coming from Japan or Korea)
# Level enters as an interaction: a good strikeout rate at AAA carries more than at A.
# V1 is scored conditional on the player debuting. It does not say who gets called up.

LEVEL_NUM <- c(DSL = 0, CPX = 1, A = 2, "A+" = 3, AA = 4, AAA = 5)
# Starting values for how many PA of league-average rate each MiLB stat is regressed
# with. Fixed for now; estimating them per level is a later refinement.
MILB_K0 <- c(k = 80, bb = 150, hr = 250, hit = 500, xbh = 250, wrc = 150)

milb_player_features <- function(milb, k0 = MILB_K0) {
  lg_ <- function(p) qlogis(pmin(pmax(p, 1e-4), 1 - 1e-4))
  m <- milb %>%
    filter(level %in% names(LEVEL_NUM), !is.na(mlbam_id), mlbam_id != "NA", PA >= 1) %>%
    mutate(hr_rate = HR / PA, lvl_num = unname(LEVEL_NUM[level]),
           wrc_c = pmin(pmax(wrc_plus, 0), 300))
  lgm <- m %>% group_by(season, level) %>%
    summarise(across(c(k_pct, bb_pct, hr_rate, babip, iso, wrc_c),
                     ~ weighted.mean(.x, PA, na.rm = TRUE), .names = "lg_{.col}"),
              .groups = "drop")
  m <- m %>% left_join(lgm, by = c("season", "level"))
  reg <- function(x, lgm, pa, k) { x <- ifelse(is.na(x), lgm, x); (x * pa + lgm * k) / (pa + k) }
  m %>%
    mutate(
      d_k   = lg_(reg(k_pct,   lg_k_pct,   PA, k0[["k"]]))   - lg_(lg_k_pct),
      d_bb  = lg_(reg(bb_pct,  lg_bb_pct,  PA, k0[["bb"]]))  - lg_(lg_bb_pct),
      d_hr  = lg_(reg(hr_rate, lg_hr_rate, PA, k0[["hr"]]))  - lg_(lg_hr_rate),
      d_hit = lg_(reg(babip,   lg_babip,   PA, k0[["hit"]])) - lg_(lg_babip),
      d_xbh = reg(iso, lg_iso, PA, k0[["xbh"]]) - lg_iso,
      mwrc  = reg(wrc_c, lg_wrc_c, PA, k0[["wrc"]])
    ) %>%
    group_by(mlbam_id, season) %>%
    summarise(milb_pa = sum(PA), lvl_num = weighted.mean(lvl_num, PA),
              top_level = level[which.max(PA)],
              across(c(d_k, d_bb, d_hr, d_hit, d_xbh, mwrc), ~ weighted.mean(.x, PA)),
              .groups = "drop")
}

# MLB debut seasons (rows of d) from `first_debut` on with at least min_pa PA
rookie_debuts <- function(d, first_debut = 2018, min_pa = 30) {
  fm <- d %>% filter(PA > 0) %>% group_by(fg_id) %>%
    summarise(debut = min(season), .groups = "drop")
  d %>% inner_join(fm, by = "fg_id") %>%
    filter(season == debut, season >= first_debut, PA >= min_pa)
}

MILB_Z <- c("d_k", "d_bb", "d_hr", "d_hit", "d_xbh")

# df needs mlbam_id and target_season. Adds the latest MiLB season within max_gap years
attach_milb <- function(df, mp, max_gap = 2) {
  cand <- df %>% distinct(mlbam_id, target_season) %>%
    inner_join(mp, by = "mlbam_id", relationship = "many-to-many") %>%
    filter(season < target_season, season >= target_season - max_gap) %>%
    group_by(mlbam_id, target_season) %>%
    slice_max(season, n = 1, with_ties = FALSE) %>% ungroup() %>%
    rename(milb_season = season)
  df %>% left_join(cand, by = c("mlbam_id", "target_season")) %>%
    mutate(has_milb = as.integer(!is.na(milb_pa)),
           across(all_of(MILB_Z), ~ coalesce(.x, 0)),
           mwrc = coalesce(mwrc, 100),
           milb_pa = coalesce(milb_pa, 0),
           lpa = log1p(milb_pa))
}

rookie_scaler <- function(df) {
  vars <- c("lvl_num", MILB_Z, "lpa", "mwrc")
  sc <- map_dfr(vars, function(v) {
    x <- df[[v]][df$has_milb == 1]
    tibble(var = v, mu = mean(x, na.rm = TRUE), sd = max(sd(x, na.rm = TRUE), 1e-6))
  })
  all_rows <- map_dfr(c("age", "lpa_mlb"), function(v) {
    tibble(var = v, mu = mean(df[[v]], na.rm = TRUE), sd = max(sd(df[[v]], na.rm = TRUE), 1e-6))
  })
  bind_rows(sc, all_rows)
}

apply_rookie_scaler <- function(df, sc) {
  nm <- c(lvl_num = "z_lvl", d_k = "z_dk", d_bb = "z_dbb", d_hr = "z_dhr",
          d_hit = "z_dhit", d_xbh = "z_dxbh", lpa = "z_mpa", mwrc = "z_mwrc", age = "z_age",
          lpa_mlb = "z_pa")
  for (v in names(nm)) {
    i <- match(v, sc$var)
    z <- (df[[v]] - sc$mu[i]) / sc$sd[i]
    df[[nm[[v]]]] <- if (v %in% c("age", "lpa_mlb")) z else ifelse(df$has_milb == 1 & is.finite(z), z, 0)
  }
  df
}

make_rookie_training <- function(d, mp, origin, first_debut = 2018, min_pa = 30) {
  deb <- rookie_debuts(d %>% filter(season <= origin), first_debut, min_pa)
  base <- deb %>% transmute(fg_id, mlbam_id, name, target_season = season, age,
                            PA, pf, wRC_plus, across(all_of(TARGET_COLS)),
                            lpa_mlb = log(PA))
  df <- attach_milb(base, mp)
  sc <- rookie_scaler(df)
  df <- apply_rookie_scaler(df, sc) %>%
    filter(n_hr > 0, n_hit > 0, n_xbh > 0) %>%
    mutate(season_f = factor(target_season), sub_tr = n_tr > 0)
  message(sprintf("Rookie training rows: %d debutants (%d with a MiLB record), debuts %d-%d",
                  nrow(df), sum(df$has_milb), first_debut, origin))
  list(data = df, scaler = sc)
}

make_rookie_formula <- function(use_pa = FALSE) {
  # z_pa (log debut-season PA) is OFF by default: playing time is partly a result of how
  # the rookie hit (bad hitters get sent down), so conditioning on actual PA leaks the
  # outcome and flatters the backtest. Keep the training and scoring populations the
  # same instead (train_min_pa below).
  base <- c("z_age", "z_lvl", "has_milb", if (use_pa) "z_pa", "(1 | season_f)")
  mk <- function(lhs, extra = character(0)) {
    brms::bf(as.formula(paste(lhs, "~", paste(c(base, extra), collapse = " + "))))
  }
  brms::mvbf(
    mk("yhbp | trials(n_hbp)"),
    mk("yk | trials(n_k)",     c("z_dk", "z_dk:z_lvl", "z_mpa")),
    mk("ybb | trials(n_bb)",   c("z_dbb", "z_dbb:z_lvl", "z_mpa")),
    mk("yhr | trials(n_hr)",   c("z_dhr", "z_dhr:z_lvl", "z_dxbh", "z_mpa")),
    mk("yhit | trials(n_hit)", c("z_dhit", "z_dhit:z_lvl", "z_mpa")),
    mk("yxbh | trials(n_xbh)", c("z_dxbh", "z_dxbh:z_lvl")),
    mk("ytr | trials(n_tr) + subset(sub_tr)"),
    rescor = FALSE
  )
}

make_rookie_priors <- function() {
  do.call(c, lapply(unname(RESPS), function(r) c(
    brms::set_prior("normal(0, 0.5)",    class = "b",   resp = r),
    brms::set_prior("exponential(4)",    class = "sd",  resp = r),
    brms::set_prior("gamma(2, 0.002)",   class = "phi", resp = r)
  )))
}

fit_rookie_model <- function(train, use_pa = FALSE, chains = 4, iter = 1500, warmup = 750, threads = 1,
                             adapt_delta = 0.95, file = NULL, seed = 2027, ...) {
  brms::brm(
    formula = make_rookie_formula(use_pa), data = train, family = brms::beta_binomial(),
    prior = make_rookie_priors(), backend = "cmdstanr",
    chains = chains, cores = chains, threads = brms::threading(threads),
    iter = iter, warmup = warmup, init = 0,
    control = list(adapt_delta = adapt_delta), seed = seed, file = file, ...
  )
}

# Fit through `origin`, project the debutants of origin + 1 who reach min_eval_pa PA.
run_rookie_origin <- function(dat, mp, origin, min_eval_pa = 100, ndraws = 1000,
                              train_min_pa = as.numeric(Sys.getenv("ROOKIE_TRAIN_MIN_PA", "100")),
                              use_pa = tolower(Sys.getenv("ROOKIE_USE_PA", "false")) == "true",
                              fit_args = list(), fit_dir = "fits") {
  tag <- paste0("rookie_min", train_min_pa, if (use_pa) "_pa" else "")
  d <- dat$d
  message("\n==== Rookie origin ", origin, " -> debutants of ", origin + 1, " ====")
  tr <- make_rookie_training(d, mp, origin, min_pa = train_min_pa)
  dir.create(fit_dir, showWarnings = FALSE)
  fit <- do.call(fit_rookie_model,
                 c(list(train = tr$data, use_pa = use_pa,
                        file = file.path(fit_dir, paste0(tag, "_fit_", origin))),
                   fit_args))

  tgt <- rookie_debuts(d %>% filter(season <= origin + 1), min_pa = min_eval_pa) %>%
    filter(season == origin + 1)
  nd <- tgt %>%
    transmute(fg_id, mlbam_id, name, target_season = season, age,
              lpa_mlb = log(PA), PA_act = PA, n_act = n, pf_act = pf, wrc_act = wRC_plus,
              k_act = SO / n, bb_act = ubb / n, hr600_act = 600 * HR / n,
              babip_act = yhit / n_hit) %>%
    filter(!is.na(wrc_act))
  nd <- attach_milb(nd, mp) %>% apply_rookie_scaler(tr$scaler) %>%
    mutate(season_f = as.character(origin))

  g    <- get_consts(dat$consts, origin)
  proj <- project_players(fit, nd, g, pf = nd$pf_act, n_sim = nd$n_act, ndraws = ndraws)
  crps <- map_dbl(seq_len(nrow(nd)), ~ crps_sample(proj$pred_wrc_draws[, .x], nd$wrc_act[.x]))

  # Baselines from the same training debutants: (1) the average rookie, (2) a
  # PA-weighted regression on age, level and the regressed MiLB wRC+
  tdat <- tr$data
  lm_fit <- lm(wRC_plus ~ z_age + z_lvl + z_mwrc + has_milb, data = tdat, weights = PA)
  nd$base_lm  <- as.numeric(predict(lm_fit, newdata = nd))
  base_const  <- weighted.mean(tdat$wRC_plus, tdat$PA, na.rm = TRUE)
  tot_n <- sum(tdat$n_hbp)

  proj$summary %>%
    mutate(origin = origin, target = origin + 1, design = tag,
           has_milb = nd$has_milb, top_level = nd$top_level, milb_pa = nd$milb_pa,
           PA_act = nd$PA_act, wrc_act = nd$wrc_act, crps = crps,
           k_act = nd$k_act, bb_act = nd$bb_act,
           hr600_act = nd$hr600_act, babip_act = nd$babip_act,
           base_wrc = base_const, base_lm = nd$base_lm,
           base_k = sum(tdat$yk) / tot_n, base_bb = sum(tdat$ybb) / tot_n,
           base_hr600 = 600 * sum(tdat$yhr) / tot_n,
           base_babip = sum(tdat$yhit) / sum(tdat$n_hit))
}

score_rookie <- function(res, by_target = TRUE) {
  grp <- if (by_target) res %>% group_by(target) else res
  grp %>%
    summarise(
      n = n(),
      with_milb = sum(has_milb),
      rmse_model = sqrt(weighted.mean((wrc_med - wrc_act)^2, PA_act)),
      rmse_lm    = sqrt(weighted.mean((base_lm - wrc_act)^2, PA_act, na.rm = TRUE)),
      rmse_const = sqrt(weighted.mean((base_wrc - wrc_act)^2, PA_act)),
      mae_model  = weighted.mean(abs(wrc_med - wrc_act), PA_act),
      mae_const  = weighted.mean(abs(base_wrc - wrc_act), PA_act),
      bias_model = weighted.mean(wrc_med - wrc_act, PA_act),
      cor_model  = cor(wrc_med, wrc_act), cor_lm = cor(base_lm, wrc_act, use = "complete.obs"),
      cover50 = mean(wrc_act >= pred_lo50 & wrc_act <= pred_hi50),
      cover80 = mean(wrc_act >= pred_lo80 & wrc_act <= pred_hi80),
      cover95 = mean(wrc_act >= pred_lo95 & wrc_act <= pred_hi95),
      k_rmse   = sqrt(weighted.mean((k_pct - k_act)^2, PA_act)),
      k_rmse0  = sqrt(weighted.mean((base_k - k_act)^2, PA_act)),
      bb_rmse  = sqrt(weighted.mean((bb_pct - bb_act)^2, PA_act)),
      bb_rmse0 = sqrt(weighted.mean((base_bb - bb_act)^2, PA_act)),
      hr_rmse  = sqrt(weighted.mean((hr_per600 - hr600_act)^2, PA_act)),
      hr_rmse0 = sqrt(weighted.mean((base_hr600 - hr600_act)^2, PA_act)),
      babip_rmse  = sqrt(weighted.mean((babip_like - babip_act)^2, PA_act)),
      babip_rmse0 = sqrt(weighted.mean((base_babip - babip_act)^2, PA_act)),
      .groups = "drop")
}
