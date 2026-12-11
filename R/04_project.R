# =============================================================================
# 04_project.R — posterior draws -> event rates -> wOBA -> wRC+ (and components)
# =============================================================================

# ---- Beta-binomial helpers ---------------------------------------------------

# TRUE if the fitted model uses a beta-binomial likelihood
fit_is_bb <- function(fit) {
  fams <- if (inherits(fit$family, "brmsfamily")) fit$family$family
          else unlist(lapply(fit$family, function(f) f$family))
  any(grepl("beta_binomial", fams))
}

# Posterior draws of the precision phi for each response, rows = draw_ids
get_phi_draws <- function(fit, ids) {
  df <- as.data.frame(posterior::as_draws_df(fit, variable = "^phi_", regex = TRUE))
  map(RESPS, function(r) {
    col <- paste0("phi_", r)
    if (!col %in% names(df)) {
      stop("Could not find ", col, " in the posterior draws. Available phi columns: ",
           paste(grep("^phi", names(df), value = TRUE), collapse = ", "), call. = FALSE)
    }
    df[[col]][ids]
  })
}

# ---- Posterior draws of the 7 conditional probabilities ----------------------
# Returns a named list (each draws x players). For a beta-binomial fit these are
# the MEAN probabilities mu; the draw ids are attached for matching phi draws.
predict_cond_probs <- function(fit, newdata, ndraws = 1000, seed = 1,
                               opts = model_opts()) {
  nd <- newdata
  for (nm in c("n_hbp", "n_k", "n_bb", "n_hr", "n_hit", "n_xbh", "n_tr")) nd[[nm]] <- 1L
  for (r in RESPS) nd[[r]] <- 0L
  nd$sub_tr <- TRUE

  set.seed(seed)
  total <- brms::ndraws(fit)
  ids   <- sort(sample(seq_len(total), min(ndraws, total)))

  epred <- function(d, r) {
    brms::posterior_epred(fit, newdata = d, resp = r, draw_ids = ids,
                          allow_new_levels = TRUE, sample_new_levels = "gaussian")
  }
  mode <- opts$season_effect
  nd_new <- nd
  nd_new$season_f <- "NEW_SEASON"       # unseen level: effect drawn from N(0, sd_season)

  res <- map(RESPS, function(r) {
    if (mode == "latest") return(epred(nd, r))
    p_new <- epred(nd_new, r)
    if (mode == "new") return(p_new)
    w <- opts$season_w                  # blend on the logit scale, draw by draw
    plogis(w * qlogis(epred(nd, r)) + (1 - w) * qlogis(p_new))
  })
  attr(res, "draw_ids") <- ids
  res
}

# Chain the conditional probabilities into unconditional per-PA event rates
compose_rates <- function(p) {
  HBP <- p$hbp;        rem <- 1 - HBP
  K   <- rem * p$k;    rem <- rem - K
  BB  <- rem * p$bb;   rem <- rem - BB
  HR  <- rem * p$hr;   rem <- rem - HR
  H   <- rem * p$hit
  XBH <- H * p$xbh
  T3  <- XBH * p$tr
  list(HBP = HBP, K = K, BB = BB, HR = HR,
       S1 = H - XBH, D2 = XBH - T3, T3 = T3, OUT = rem - H)
}

# Posterior predictive season for n_vec PA per player. Each step draws a
# player-season probability (from Beta(mu*phi, (1-mu)*phi) if phi is given, i.e.
# the beta-binomial), then binomial luck. Returns wOBA and the component rates.
simulate_season <- function(p, n_vec, g, phi = NULL) {
  D <- nrow(p$hbp); P <- ncol(p$hbp)
  N <- matrix(rep(as.integer(n_vec), each = D), nrow = D)
  rb <- function(size, prob, ph = NULL) {
    pr <- as.vector(prob)
    if (!is.null(ph)) {
      s  <- rep(ph, times = P)                 # phi draw d for every player
      pb <- rbeta(length(pr), pr * s, (1 - pr) * s)
      pr <- ifelse(is.na(pb), pr, pb)
    }
    matrix(rbinom(length(pr), as.vector(size), pr), nrow = D)
  }
  hbp <- rb(N, p$hbp, phi$hbp); r <- N - hbp
  k   <- rb(r, p$k,   phi$k);   r <- r - k
  bb  <- rb(r, p$bb,  phi$bb);  r <- r - bb
  hr  <- rb(r, p$hr,  phi$hr);  r <- r - hr
  n_hit <- r                                    # BABIP denominator
  h   <- rb(r, p$hit,  phi$hit)
  xbh <- rb(h, p$xbh,  phi$xbh)
  t3  <- rb(xbh, p$tr, phi$tr)
  woba <- (g$wbb * bb + g$whbp * hbp + g$w1b * (h - xbh) + g$w2b * (xbh - t3) +
             g$w3b * t3 + g$whr * hr) / N
  list(woba  = woba,
       k     = k / N,
       bb    = bb / N,
       hr600 = 600 * hr / N,
       babip = h / pmax(n_hit, 1))
}

# ---- Summaries ----------------------------------------------------------------
col_q <- function(m, pr) apply(m, 2, quantile, probs = pr, names = FALSE)

PRED_LEVELS <- c(lo95 = 0.025, lo80 = 0.10, lo50 = 0.25,
                 hi50 = 0.75, hi80 = 0.90, hi95 = 0.975)

# Adds <prefix>_lo95 ... <prefix>_hi95 columns from a draws x players matrix
add_pred_q <- function(df, m, prefix) {
  for (nm in names(PRED_LEVELS)) {
    df[[paste0(prefix, "_", nm)]] <- col_q(m, PRED_LEVELS[[nm]])
  }
  df
}

# g: league constants of the latest training season (rates are projected at
#    that season's run environment, so wRC+ is computed relative to it).
# pf: park factor per player (ratio). n_sim: optional PA per player for the
#    posterior predictive distribution of an observed season line.
#
# wrc_lo80 / wrc_hi80 describe uncertainty in the EXPECTED wRC+ (parameter
# uncertainty only). The pred_* columns are the predictive intervals for an
# observed season (talent variation + luck) and are the ones to use for coverage.
project_players <- function(fit, newdata, g, pf = rep(1, nrow(newdata)),
                            n_sim = NULL, ndraws = 1000) {
  p    <- predict_cond_probs(fit, newdata, ndraws)
  r    <- compose_rates(p)
  woba <- woba_from_rates(r, g)
  wrc  <- wrc_plus_from_woba(woba, pf, g)

  summ <- newdata %>%
    select(fg_id, name, mlbam_id, age) %>%
    mutate(
      pf        = pf,
      wrc_med   = col_q(wrc, 0.5),
      wrc_lo80  = col_q(wrc, 0.1),
      wrc_hi80  = col_q(wrc, 0.9),
      woba_med  = col_q(woba, 0.5),
      k_pct     = colMeans(r$K),
      bb_pct    = colMeans(r$BB),
      hr_per600 = 600 * colMeans(r$HR),
      babip_like = colMeans(p$hit),             # = BABIP (same denominator)
      iso_like  = colMeans(r$D2 + 2 * r$T3 + 3 * r$HR) /
                  colMeans(1 - r$HBP - r$BB)          # approx ISO (per AB)
    )

  out <- list(summary = summ, wrc_draws = wrc, woba_draws = woba, cond_probs = p)

  if (!is.null(n_sim)) {
    phi <- if (fit_is_bb(fit)) get_phi_draws(fit, attr(p, "draw_ids")) else NULL
    sim <- simulate_season(p, n_sim, g, phi)
    pwrc <- wrc_plus_from_woba(sim$woba, pf, g)
    out$pred_wrc_draws <- pwrc
    out$sim <- sim
    s <- out$summary
    s <- add_pred_q(s, pwrc,      "pred")
    s <- add_pred_q(s, sim$k,     "pred_k")
    s <- add_pred_q(s, sim$bb,    "pred_bb")
    s <- add_pred_q(s, sim$hr600, "pred_hr600")
    s <- add_pred_q(s, sim$babip, "pred_babip")
    out$summary <- s
  }
  out
}
