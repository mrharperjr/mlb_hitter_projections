# =============================================================================
# 06_score_components.R — score the component projections (K%, BB%, HR, BABIP)
# =============================================================================
# Components are per plate appearance on the wOBA denominator n (= PA - IBB - SH):
#   k_pct      SO / n            bb_pct     uBB / n
#   hr_per600  600 * HR / n      babip      (1B+2B+3B) / (AB - SO - HR + SF)
# The baseline for each is the regressed 3-season weighted rate (the "eb" idea
# from test_walk_rate.R), built from the same lagged features as the model.

component_spec <- function() {
  data.frame(
    name = c("k_pct", "bb_pct", "hr_per600", "babip"),
    proj = c("k_pct", "bb_pct", "hr_per600", "babip_like"),
    act  = c("k_act", "bb_act", "hr600_act", "babip_act"),
    base = c("base_k", "base_bb", "base_hr600", "base_babip"),
    pred = c("pred_k", "pred_bb", "pred_hr600", "pred_babip"),
    stringsAsFactors = FALSE
  )
}

# Weighted by actual PA. Coverage uses the predictive intervals (pred_*).
score_components <- function(res, by_origin = FALSE) {
  spec <- component_spec()
  keys <- intersect(c("design", if (by_origin) "target"), names(res))
  map_dfr(seq_len(nrow(spec)), function(i) {
    sp <- spec[i, ]
    x <- res
    x$.p <- x[[sp$proj]]
    x$.a <- x[[sp$act]]
    x$.b <- x[[sp$base]]
    for (l in c("lo50", "hi50", "lo80", "hi80", "lo95", "hi95")) {
      x[[paste0(".", l)]] <- x[[paste0(sp$pred, "_", l)]]
    }
    grp <- if (length(keys)) x %>% group_by(across(all_of(keys))) else x
    grp %>%
      summarise(
        component     = sp$name,
        n_players     = n(),
        mean_actual   = weighted.mean(.a, PA_act),
        rmse_model    = sqrt(weighted.mean((.p - .a)^2, PA_act)),
        rmse_baseline = sqrt(weighted.mean((.b - .a)^2, PA_act)),
        bias_model    = weighted.mean(.p - .a, PA_act),
        bias_baseline = weighted.mean(.b - .a, PA_act),
        cor_model     = cor(.p, .a),
        cor_baseline  = cor(.b, .a),
        cover50       = mean(.a >= .lo50 & .a <= .hi50),
        cover80       = mean(.a >= .lo80 & .a <= .hi80),
        cover95       = mean(.a >= .lo95 & .a <= .hi95),
        .groups = "drop"
      )
  })
}
