# =============================================================================
# 03_model.R — multivariate hierarchical binomial / beta-binomial model in brms
# =============================================================================
#
# Seven conditional sub-models, one per step of the PA chain. Each has:
#   * a smooth aging curve            s(age)
#   * a log-PA term                   z_lpa
#   * its own lagged rate             slope on z_<stat>   (or offset(x_<stat>))
#   * process features                z_*  (swing decisions, contact, damage, speed)
#   * a season effect                 (1 | season_f)
#   * optionally a player effect      (1 | p | fg_id)   (correlated across outcomes)
#
# Design switches (environment variables, so GitHub matrix jobs can set them).
# The defaults are the design that won the 5-origin backtest ("slope_nopl_bb"):
#   USE_OFFSET     "false" (default): free slope on the standardized lagged rate,
#                  so the model LEARNS how much extra regression to apply.
#                  "true": the rate enters as an offset (slope fixed at 1). It
#                  over-spread the projections and only tied Marcel.
#   PLAYER_RE      "false" (default): no player effect. The lagged rate already
#                  carries a player's history; the effect re-learns the same
#                  outcomes, added nothing, and converged worse (R-hat up to 1.07).
#                  "true": correlated player effects (7x7 skill covariance).
#   BETA_BINOMIAL  "true" (default): extra player-season variation beyond binomial
#                  luck (a precision phi per outcome). Makes intervals honest.
#   FEATURES       "all" (default). Feature-group ablation of the process features:
#                    "lag"                  none (own lagged rate + age + season only)
#                    "decisions"            swing decisions only
#                    "decisions+contact"    several groups joined with +
#                    "-damage"              everything except the damage group
#                  Groups: decisions, contact, damage, speed (see FEATURE_GROUPS).
# design_tag() names the combination, e.g. "slope_nopl_bb", "slope_nopl_bb_lag".

FEATURE_GROUPS <- list(
  decisions = c("z_o_swing", "z_z_swing", "z_zone"),
  contact   = c("z_o_contact", "z_z_contact"),
  damage    = c("z_barrel", "z_hardhit", "z_ev", "z_fb", "z_pull", "z_ld", "z_gb",
                "z_iffb"),
  speed     = c("z_sprint")
)

model_opts <- function() {
  flag <- function(name, default) tolower(Sys.getenv(name, default)) == "true"
  list(player_re = flag("PLAYER_RE", "false"),
       offset    = flag("USE_OFFSET", "false"),
       bb        = flag("BETA_BINOMIAL", "true"),
       features  = tolower(trimws(Sys.getenv("FEATURES", "all"))),
       # How the projection treats the league-wide season effect (projection-time
       # only; it does not change the fit):
       #   latest = carry the most recent season's effect forward (random walk)
       #   new    = a fresh draw from the estimated season distribution (mean 0)
       #   blend  = logit-scale mix: SEASON_W * latest + (1 - SEASON_W) * new
       # sd of the normal prior on the process-feature coefficients (logit scale,
       # standardized predictors). 0.5 = the original weak prior; smaller values
       # shrink the process features harder (less spread in projections).
       feature_sd = as.numeric(Sys.getenv("FEATURE_PRIOR_SD", "0.5")),
       season_effect = tolower(trimws(Sys.getenv("SEASON_EFFECT", "latest"))),
       season_w      = as.numeric(Sys.getenv("SEASON_W", "0.5")))
}

# Feature spec -> names of the selected feature groups
selected_groups <- function(spec) {
  all_g <- names(FEATURE_GROUPS)
  spec  <- tolower(trimws(spec))
  if (spec %in% c("", "all")) return(all_g)
  if (spec == "lag") return(character(0))
  drop <- startsWith(spec, "-")
  req  <- strsplit(sub("^-", "", spec), "[+]")[[1]]
  bad  <- setdiff(req, all_g)
  if (length(bad)) {
    stop("Unknown feature group(s): ", paste(bad, collapse = ", "),
         ". Use all, lag, or groups from {", paste(all_g, collapse = ", "),
         "} joined with + (prefix - to drop them).", call. = FALSE)
  }
  if (drop) setdiff(all_g, req) else req
}

# File/label-safe version of the feature spec
feature_tag <- function(spec) {
  spec <- tolower(trimws(spec))
  gsub("[+]", "-", sub("^-", "no-", spec))
}

# Identifies the FIT (what the cached fit file depends on)
fit_tag <- function(opts = model_opts()) {
  paste0(if (opts$offset) "off" else "slope", "_",
         if (opts$player_re) "pl" else "nopl",
         if (opts$bb) "_bb" else "",
         if (!opts$features %in% c("", "all")) paste0("_", feature_tag(opts$features)) else "",
         if (!isTRUE(all.equal(opts$feature_sd, 0.5))) paste0("_fp", round(100 * opts$feature_sd)) else "",
         if (!identical(as.numeric(LAG_WEIGHTS), as.numeric(LAG_WEIGHTS_DEFAULT)))
           paste0("_lw", paste(round(100 * LAG_WEIGHTS), collapse = "-")) else "")
}

# Identifies the projection design (fit + projection-time choices)
design_tag <- function(opts = model_opts()) {
  paste0(fit_tag(opts),
         switch(opts$season_effect,
                latest = "",
                new    = "_senew",
                blend  = paste0("_seb", round(100 * opts$season_w)),
                stop("SEASON_EFFECT must be latest, new or blend", call. = FALSE)))
}

# post_terms = FALSE drops the shift-ban interactions (z_pull:post2023, z_gb:post2023).
# They are only identifiable when the training data contain post-2023 rows; without
# any, their coefficients just return the prior and blow up the 2023 intervals
# (seen in the 2022-origin backtest). fit_model() sets this from the training data.
make_formula <- function(opts = model_opts(), post_terms = TRUE) {
  base    <- c("s(age, k = 4)", "z_lpa")
  re_core <- if (opts$player_re) "(1 | p | fg_id) + (1 | season_f)" else "(1 | season_f)"
  re_tr   <- if (opts$player_re) "(1 | fg_id) + (1 | season_f)"     else "(1 | season_f)"

  # Process features allowed by the ablation spec (the own-rate term always stays)
  allowed <- unlist(FEATURE_GROUPS[selected_groups(opts$features)], use.names = FALSE)
  keep <- function(feats) {
    feats <- feats[!(grepl("post2023", feats) & !post_terms)]
    feats[sub(":.*$", "", feats) %in% allowed]
  }
  # Own lagged rate: free slope (default) or fixed-slope offset (x_ = logit of the rate)
  own <- function(s) if (opts$offset) paste0("offset(x_", s, ")") else paste0("z_", s)
  mk <- function(lhs, own_term, feats = character(0), re = re_core) {
    brms::bf(as.formula(paste(lhs, "~",
                              paste(c(base, own_term, keep(feats), re), collapse = " + "))))
  }

  brms::mvbf(
    # Hit by pitch: mostly a player trait
    mk("yhbp | trials(n_hbp)", own("hbp")),
    # Strikeouts: swing decisions + contact
    mk("yk | trials(n_k)", own("k"),
       c("z_o_swing", "z_z_swing", "z_o_contact", "z_z_contact")),
    # Walks: swing decisions + how pitchers attack the hitter (Zone%)
    mk("ybb | trials(n_bb)", own("bb"),
       c("z_o_swing", "z_z_swing", "z_zone", "z_z_contact")),
    # HR per contact: damage + launch/direction
    mk("yhr | trials(n_hr)", own("hr"),
       c("z_barrel", "z_hardhit", "z_ev", "z_fb", "z_pull")),
    # Hits on balls in play (= BABIP): contact quality, batted-ball mix, speed, shift ban
    mk("yhit | trials(n_hit)", own("hit"),
       c("z_hardhit", "z_ld", "z_gb", "z_iffb", "z_sprint",
         "z_pull", "z_pull:post2023", "z_gb:post2023")),
    # Extra-base share of non-HR hits
    mk("yxbh | trials(n_xbh)", own("xbh"),
       c("z_hardhit", "z_barrel", "z_ld", "z_pull", "z_sprint")),
    # Triples share of XBH: speed, heavily pooled (independent player effect:
    # this sub-model uses subset(), so it cannot join the correlated block)
    mk("ytr | trials(n_tr) + subset(sub_tr)", own("tr"), "z_sprint", re = re_tr),
    rescor = FALSE
  )
}

# In multivariate brms models, b / sd / sds / phi priors must be set per response
# (resp = ...); a prior without resp matches no parameter. The LKJ prior exists
# only when the correlated player effect does, and phi only for the beta-binomial,
# so each is added conditionally (a prior for a missing parameter makes brms error).
#
# phi prior: gamma(2, 0.002) has mean 1000 and mode 500. The fitted phi values
# (about 90 for triples up to ~1,000 for BABIP) are data-driven: posterior sds
# are well below the prior sd of ~707.
make_priors <- function(opts = model_opts(), train = NULL, post_terms = TRUE) {
  per_resp <- lapply(unname(RESPS), function(r) {
    pri <- c(
      brms::set_prior("normal(0, 0.5)", class = "b",   resp = r),  # standardized predictors, logit scale
      brms::set_prior("exponential(4)", class = "sd",  resp = r),  # residual player / season spread
      brms::set_prior("exponential(2)", class = "sds", resp = r)   # aging-curve wiggliness
    )
    if (opts$bb) pri <- c(pri, brms::set_prior("gamma(2, 0.002)", class = "phi", resp = r))
    pri
  })
  pri <- do.call(c, per_resp)
  if (opts$player_re) pri <- c(pri, brms::set_prior("lkj(2)", class = "cor"))

  # Tighter prior on the process-feature coefficients only (not the own-rate slope,
  # the age curve or z_lpa). Uses get_prior() to find the coefficients that really
  # exist in each response's formula, including the post2023 interactions.
  if (!isTRUE(all.equal(opts$feature_sd, 0.5)) && !is.null(train)) {
    feat <- unlist(FEATURE_GROUPS[selected_groups(opts$features)])
    gp <- brms::get_prior(make_formula(opts, post_terms), data = train,
                          family = if (opts$bb) brms::beta_binomial() else binomial())
    gp <- gp[gp$class == "b" & nzchar(gp$coef) & nzchar(gp$resp), , drop = FALSE]
    gp <- gp[sub(":.*$", "", gp$coef) %in% feat, , drop = FALSE]
    if (nrow(gp) > 0) {
      pri <- c(pri, do.call(c, lapply(seq_len(nrow(gp)), function(i) {
        brms::set_prior(sprintf("normal(0, %g)", opts$feature_sd), class = "b",
                        coef = gp$coef[i], resp = gp$resp[i])
      })))
    }
    message("Feature prior sd = ", opts$feature_sd, " applied to ", nrow(gp), " coefficients")
  }
  pri
}

fit_model <- function(train, chains = 4, iter = 1500, warmup = 750,
                      threads = 2, adapt_delta = 0.9, file = NULL, seed = 2027,
                      opts = model_opts(), ...) {
  post_terms <- any(train$post2023 == 1, na.rm = TRUE)
  message("Model design: ", design_tag(opts),
          " | feature groups: ", paste(selected_groups(opts$features), collapse = "+"),
          " | shift-ban terms: ", post_terms)
  brms::brm(
    formula = make_formula(opts, post_terms),
    data    = train,
    family  = if (opts$bb) brms::beta_binomial() else binomial(),
    prior   = make_priors(opts, train, post_terms),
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
