# =============================================================================
# 03_model.R — multivariate hierarchical binomial model in brms
# =============================================================================
#
# Seven conditional binomial sub-models, one per step of the PA chain. Each has:
#   * a smooth aging curve            s(age)
#   * a log-PA term                   z_lpa
#   * its own lagged rate             offset(x_<stat>)   or slope on z_<stat>
#   * process features                z_*  (swing decisions, contact, damage, ...)
#   * a season effect                 (1 | season_f)
#   * optionally a player effect      (1 | p | fg_id)   (correlated across outcomes)
#
# Two design switches (environment variables, so GitHub matrix jobs can set them):
#   USE_OFFSET = "true" (default): the regressed lagged rate of the outcome enters
#                as an OFFSET (slope fixed at 1); the model learns adjustments to
#                it. "false": a free slope on the standardized rate.
#   PLAYER_RE  = "false" (default): no player effect. The lagged rate already
#                carries a player's history, and a player effect learns from the
#                same outcomes a second time (it hurt in test_walk_rate.R).
#                "true": correlated player effects (7x7 skill covariance).
# design_tag() names the combination, e.g. "off_nopl", "slope_pl".

model_opts <- function() {
  flag <- function(name, default) tolower(Sys.getenv(name, default)) == "true"
  list(player_re = flag("PLAYER_RE", "false"),
       offset    = flag("USE_OFFSET", "true"))
}

design_tag <- function(opts = model_opts()) {
  paste0(if (opts$offset) "off" else "slope", "_", if (opts$player_re) "pl" else "nopl")
}

make_formula <- function(opts = model_opts()) {
  base    <- c("s(age, k = 4)", "z_lpa")
  re_core <- if (opts$player_re) "(1 | p | fg_id) + (1 | season_f)" else "(1 | season_f)"
  re_tr   <- if (opts$player_re) "(1 | fg_id) + (1 | season_f)"     else "(1 | season_f)"
  # Own lagged rate: fixed-slope offset (x_ = logit of the regressed rate) or a slope
  own <- function(s) if (opts$offset) paste0("offset(x_", s, ")") else paste0("z_", s)
  mk <- function(lhs, x, re = re_core) {
    brms::bf(as.formula(paste(lhs, "~", paste(c(base, x, re), collapse = " + "))))
  }

  brms::mvbf(
    # Hit by pitch: mostly a player trait
    mk("yhbp | trials(n_hbp)", own("hbp")),
    # Strikeouts: swing decisions + contact
    mk("yk | trials(n_k)",
       c(own("k"), "z_o_swing", "z_z_swing", "z_o_contact", "z_z_contact")),
    # Walks: swing decisions + how pitchers attack the hitter (Zone%)
    mk("ybb | trials(n_bb)",
       c(own("bb"), "z_o_swing", "z_z_swing", "z_zone", "z_z_contact")),
    # HR per contact: damage + launch/direction
    mk("yhr | trials(n_hr)",
       c(own("hr"), "z_barrel", "z_hardhit", "z_ev", "z_fb", "z_pull")),
    # Hits on balls in play: contact quality, batted-ball mix, speed, shift ban
    mk("yhit | trials(n_hit)",
       c(own("hit"), "z_hardhit", "z_ld", "z_gb", "z_iffb", "z_sprint",
         "z_pull", "z_pull:post2023", "z_gb:post2023")),
    # Extra-base share of non-HR hits
    mk("yxbh | trials(n_xbh)",
       c(own("xbh"), "z_hardhit", "z_barrel", "z_ld", "z_pull", "z_sprint")),
    # Triples share of XBH: speed, heavily pooled (independent player effect:
    # this sub-model uses subset(), so it cannot join the correlated block)
    mk("ytr | trials(n_tr) + subset(sub_tr)",
       c(own("tr"), "z_sprint"), re = re_tr),
    rescor = FALSE
  )
}

# In multivariate brms models, b / sd / sds priors must be set per response
# (resp = ...); a prior without resp matches no parameter. The LKJ prior exists
# only when the correlated player effect does, so it is added conditionally
# (a prior for a missing parameter makes brms error).
make_priors <- function(opts = model_opts()) {
  per_resp <- lapply(unname(RESPS), function(r) {
    c(
      brms::set_prior("normal(0, 0.5)", class = "b",   resp = r),  # standardized predictors, logit scale
      brms::set_prior("exponential(4)", class = "sd",  resp = r),  # residual player / season spread
      brms::set_prior("exponential(2)", class = "sds", resp = r)   # aging-curve wiggliness
    )
  })
  pri <- do.call(c, per_resp)
  if (opts$player_re) pri <- c(pri, brms::set_prior("lkj(2)", class = "cor"))
  pri
}

fit_model <- function(train, chains = 4, iter = 1500, warmup = 750,
                      threads = 2, adapt_delta = 0.9, file = NULL, seed = 2027,
                      opts = model_opts(), ...) {
  message("Model design: ", design_tag(opts))
  brms::brm(
    formula = make_formula(opts),
    data    = train,
    family  = binomial(),
    prior   = make_priors(opts),
    backend = "cmdstanr",
    chains  = chains, cores = chains,
    threads = brms::threading(threads),
    iter    = iter, warmup = warmup,
    init    = 0,
    control = list(adapt_delta = adapt_delta),
    seed    = seed,
    file    = file,
    ...
  )
}
