# =============================================================================
# 03_model.R — multivariate hierarchical binomial model in brms
# =============================================================================
#
# Seven conditional binomial sub-models, one per step of the PA chain. Each has:
#   * a smooth aging curve            s(age)
#   * regressed lagged features       z_*   (its own history + process skills)
#   * a season effect                 (1 | season_f)   run environment, ball, rules
#   * a player effect                 (1 | p | fg_id)  persistent residual skill
#
# The "|p|" ID makes the player effects CORRELATED across the six core
# outcomes: a 7x7 covariance matrix of latent skills (e.g., a hitter who beats
# his projected HR rate also tends to beat his K rate in the other direction).
# Triples get an independent player effect because that sub-model uses
# subset() (players with no XBH have zero trials).

make_formula <- function() {
  base    <- c("s(age, k = 4)", "z_lpa")
  re_core <- "(1 | p | fg_id) + (1 | season_f)"
  mk <- function(lhs, x, re = re_core) {
    brms::bf(as.formula(paste(lhs, "~", paste(c(base, x, re), collapse = " + "))))
  }

  brms::mvbf(
    # Hit by pitch: mostly a player trait
    mk("yhbp | trials(n_hbp)", "z_hbp"),
    # Strikeouts: swing decisions + contact
    mk("yk | trials(n_k)",
       c("z_k", "z_o_swing", "z_z_swing", "z_o_contact", "z_z_contact")),
    # Walks: swing decisions + how pitchers attack the hitter (Zone%)
    mk("ybb | trials(n_bb)",
       c("z_bb", "z_o_swing", "z_z_swing", "z_zone", "z_z_contact")),
    # HR per contact: damage + launch/direction
    mk("yhr | trials(n_hr)",
       c("z_hr", "z_barrel", "z_hardhit", "z_ev", "z_fb", "z_pull")),
    # Hits on balls in play: contact quality, batted-ball mix, speed, shift ban
    mk("yhit | trials(n_hit)",
       c("z_hit", "z_hardhit", "z_ld", "z_gb", "z_iffb", "z_sprint",
         "z_pull", "z_pull:post2023", "z_gb:post2023")),
    # Extra-base share of non-HR hits
    mk("yxbh | trials(n_xbh)",
       c("z_xbh", "z_hardhit", "z_barrel", "z_ld", "z_pull", "z_sprint")),
    # Triples share of XBH: speed, heavily pooled
    mk("ytr | trials(n_tr) + subset(sub_tr)",
       c("z_tr", "z_sprint"), re = "(1 | fg_id) + (1 | season_f)"),
    rescor = FALSE
  )
}

# In multivariate brms models, b / sd / sds priors must be set per response
# (resp = ...); a prior without resp matches no parameter. The LKJ prior on
# correlations is global, so it is set once.
make_priors <- function() {
  per_resp <- lapply(unname(RESPS), function(r) {
    c(
      brms::set_prior("normal(0, 0.5)", class = "b",   resp = r),  # standardized predictors, logit scale
      brms::set_prior("exponential(4)", class = "sd",  resp = r),  # residual player / season spread
      brms::set_prior("exponential(2)", class = "sds", resp = r)   # aging-curve wiggliness
    )
  })
  do.call(c, c(per_resp, list(brms::set_prior("lkj(2)", class = "cor"))))
}

fit_model <- function(train, chains = 4, iter = 1500, warmup = 750,
                      threads = 2, adapt_delta = 0.9, file = NULL, seed = 2027, ...) {
  brms::brm(
    formula = make_formula(),
    data    = train,
    family  = binomial(),
    prior   = make_priors(),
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
