# =============================================================================
# 04_project.R — posterior draws -> event rates -> wOBA -> wRC+
# =============================================================================

# Posterior draws of the 7 conditional probabilities (each draws x players)
predict_cond_probs <- function(fit, newdata, ndraws = 1000, seed = 1) {
  nd <- newdata
  for (nm in c("n_hbp", "n_k", "n_bb", "n_hr", "n_hit", "n_xbh", "n_tr")) nd[[nm]] <- 1L
  for (r in RESPS) nd[[r]] <- 0L
  nd$sub_tr <- TRUE

  set.seed(seed)
  total <- brms::ndraws(fit)
  ids   <- sort(sample(seq_len(total), min(ndraws, total)))

  map(RESPS, function(r) {
    brms::posterior_epred(fit, newdata = nd, resp = r, draw_ids = ids,
                          allow_new_levels = TRUE, sample_new_levels = "gaussian")
  })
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

# Posterior predictive wOBA for a season of n_vec PA (adds binomial luck)
simulate_woba <- function(p, n_vec, g) {
  D  <- nrow(p$hbp)
  N  <- matrix(rep(as.integer(n_vec), each = D), nrow = D)
  rb <- function(size, prob) {
    matrix(rbinom(length(size), as.vector(size), as.vector(prob)), nrow = D)
  }
  hbp <- rb(N, p$hbp); r <- N - hbp
  k   <- rb(r, p$k);   r <- r - k
  bb  <- rb(r, p$bb);  r <- r - bb
  hr  <- rb(r, p$hr);  r <- r - hr
  h   <- rb(r, p$hit)
  xbh <- rb(h, p$xbh)
  t3  <- rb(xbh, p$tr)
  (g$wbb * bb + g$whbp * hbp + g$w1b * (h - xbh) + g$w2b * (xbh - t3) +
     g$w3b * t3 + g$whr * hr) / N
}

# g: league constants of the latest training season (rates are projected at
#    that season's run environment, so wRC+ is computed relative to it).
# pf: park factor per player (ratio). n_sim: optional PA per player for the
#    posterior predictive distribution of an observed season line.
project_players <- function(fit, newdata, g, pf = rep(1, nrow(newdata)),
                            n_sim = NULL, ndraws = 1000) {
  p    <- predict_cond_probs(fit, newdata, ndraws)
  r    <- compose_rates(p)
  woba <- woba_from_rates(r, g)
  wrc  <- wrc_plus_from_woba(woba, pf, g)

  q <- function(m, pr) apply(m, 2, quantile, probs = pr, names = FALSE)

  summ <- newdata %>%
    select(fg_id, name, mlbam_id, age) %>%
    mutate(
      pf        = pf,
      wrc_med   = q(wrc, 0.5),
      wrc_lo80  = q(wrc, 0.1),
      wrc_hi80  = q(wrc, 0.9),
      woba_med  = q(woba, 0.5),
      k_pct     = colMeans(r$K),
      bb_pct    = colMeans(r$BB),
      hr_per600 = 600 * colMeans(r$HR),
      babip_like = colMeans(p$hit),
      iso_like  = colMeans(r$D2 + 2 * r$T3 + 3 * r$HR) /
                  colMeans(1 - r$HBP - r$BB)          # approx ISO (per AB)
    )

  out <- list(summary = summ, wrc_draws = wrc, woba_draws = woba, cond_probs = p)

  if (!is.null(n_sim)) {
    pw   <- simulate_woba(p, n_sim, g)
    pwrc <- wrc_plus_from_woba(pw, pf, g)
    out$pred_wrc_draws <- pwrc
    out$summary <- out$summary %>%
      mutate(pred_lo95 = q(pwrc, 0.025), pred_lo80 = q(pwrc, 0.10),
             pred_lo50 = q(pwrc, 0.25),  pred_hi50 = q(pwrc, 0.75),
             pred_hi80 = q(pwrc, 0.90),  pred_hi95 = q(pwrc, 0.975))
  }
  out
}
