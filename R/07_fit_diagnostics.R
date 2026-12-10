# =============================================================================
# 07_fit_diagnostics.R — export fit diagnostics so they survive the GitHub runner
# =============================================================================
# Fitted models stay on the runner, so each job writes small CSVs next to its
# backtest file. Every block is wrapped in tryCatch: a failure here only prints a
# message and never stops the backtest.
#
#   age_curve_<origin>_<design>.csv   smooth aging effect per outcome (logit scale,
#                                     centred; 80% band). Compare shapes, not levels.
#   phi_<origin>_<design>.csv         posterior summary of the beta-binomial phi
#   fixef_<origin>_<design>.csv       fixed effects (lagged-rate slopes, features)
#   fit_diag_<origin>_<design>.csv    divergences, transitions, max R-hat

export_fit_diagnostics <- function(fit, origin, out_dir = "output") {
  dir.create(out_dir, showWarnings = FALSE)
  tag <- paste0(origin, "_", design_tag())
  path <- function(prefix) file.path(out_dir, sprintf("%s_%s.csv", prefix, tag))

  # 1. Aging curves
  tryCatch({
    ages <- data.frame(age = 20:40)
    curves <- map_dfr(RESPS, function(r) {
      sm <- brms::posterior_smooths(fit, smooth = "s(age, k = 4)", resp = r,
                                    newdata = ages)
      data.frame(resp = r, age = ages$age,
                 est  = colMeans(sm),
                 lo80 = apply(sm, 2, quantile, probs = 0.10),
                 hi80 = apply(sm, 2, quantile, probs = 0.90))
    })
    readr::write_csv(curves, path("age_curve"))
  }, error = function(e) message("Age-curve export skipped: ", conditionMessage(e)))

  # 2. Beta-binomial precision
  tryCatch({
    if (fit_is_bb(fit)) {
      s <- posterior::summarise_draws(
        posterior::as_draws_df(fit, variable = "^phi_", regex = TRUE))
      readr::write_csv(as.data.frame(s), path("phi"))
    }
  }, error = function(e) message("phi export skipped: ", conditionMessage(e)))

  # 3. Fixed effects: the learned slope on each lagged rate (<1 = extra regression),
  #    process-feature coefficients, intercepts. Needed to read the ablation results.
  tryCatch({
    fx <- as.data.frame(brms::fixef(fit))
    fx <- cbind(parameter = rownames(fx), fx)
    rownames(fx) <- NULL
    readr::write_csv(fx, path("fixef"))
  }, error = function(e) message("Fixed-effect export skipped: ", conditionMessage(e)))

  # 4. Sampler health
  tryCatch({
    np  <- brms::nuts_params(fit)
    div <- np$Value[np$Parameter == "divergent__"]
    rh  <- brms::rhat(fit)
    readr::write_csv(
      data.frame(origin = origin, design = design_tag(),
                 divergent = sum(div), transitions = length(div),
                 max_rhat = max(rh, na.rm = TRUE)),
      path("fit_diag"))
  }, error = function(e) message("Sampler diagnostics skipped: ", conditionMessage(e)))

  invisible(NULL)
}
