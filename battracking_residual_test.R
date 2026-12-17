# =============================================================================
# battracking_residual_test.R — does last season's bat tracking improve our projections?
# =============================================================================
#   Rscript battracking_residual_test.R [design]
#
# Idea: leave the fitted model alone and learn a small, shrunk correction to its OWN
# out-of-sample backtest errors from last season's Savant bat tracking.
#   residual = actual - projected   ~   projected + bat tracking (ridge)
# The correction for target season T is trained only on earlier target seasons, so it never
# sees T. Bat tracking starts in 2023, so a t-1 feature exists for targets 2024 onward:
#   target 2025: trained on 2024 only;  target 2026: trained on 2024 and 2025.
# Methods compared on the same hitters (those with bat tracking in t-1):
#   model       the backtest projection as is
#   recal       model + ridge on its own projection only (fixes bias/spread, no bat tracking)
#   bt_speed    recal + bat speed + swing length
#   bt_path     bt_speed + swing path and stance (needs bat_tracking_swing_path_<yr>.csv)
# The honest question is bt_* versus recal (not versus model): recal absorbs plain
# recalibration, so any gain left over comes from the bat-tracking information.
# Inputs: output/backtest_players.csv (combine_backtest.R), data/battracking/*.csv
for (f in list.files("R", full.names = TRUE)) source(f)
args         <- commandArgs(trailingOnly = TRUE)
design_name  <- if (length(args) >= 1) args[1] else Sys.getenv("DESIGN", "slope_nopl_bb")
players_file <- Sys.getenv("PLAYERS_FILE", "output/backtest_players.csv")
LAST  <- as.integer(Sys.getenv("LAST_SEASON", "2026"))
N_BOOT <- 1000
set.seed(2027)
dir.create("output", showWarnings = FALSE)

res <- readr::read_csv(players_file, show_col_types = FALSE,
                       col_types = readr::cols(fg_id = readr::col_character(),
                                               mlbam_id = readr::col_character(),
                                               .default = readr::col_guess())) %>%
  filter(design == design_name, !is.na(mlbam_id))
bt <- load_battracking(2023:LAST) %>%
  mutate(bt_season = season) %>% select(-season, -name, -any_of(c("swings")))
dat <- res %>% mutate(bt_season = target - 1L) %>%
  inner_join(bt, by = c("mlbam_id", "bt_season"))
message(sprintf("Backtest rows %d; with bat tracking in the prior season: %d (targets %s)",
                nrow(res), nrow(dat), paste(sort(unique(dat$target)), collapse = ", ")))

SPEC <- tibble::tribble(
  ~name,       ~proj,        ~act,
  "wrc_plus",  "wrc_med",    "wrc_act",
  "k_pct",     "k_pct",      "k_act",
  "bb_pct",    "bb_pct",     "bb_act",
  "hr_per600", "hr_per600",  "hr600_act",
  "babip",     "babip_like", "babip_act")
FEAT_A <- intersect(c("bat_speed", "swing_len"), names(dat))
FEAT_B <- intersect(c(FEAT_A, "swing_tilt", "attack_ang", "ideal_aa", "attack_dir",
                      "icpt_plate", "stance_y", "stance_x"), names(dat))
have_path <- length(setdiff(FEAT_B, FEAT_A)) > 0
if (!have_path) message("No swing-path columns found: bt_path will be skipped.")

# ---- ridge helpers (predictors standardized on the training rows) --------------
ridge_fit <- function(X, y, lambda) {
  mu <- colMeans(X); s <- apply(X, 2, sd); s[!is.finite(s) | s == 0] <- 1
  Z <- scale(X, mu, s); ym <- mean(y)
  list(mu = mu, s = s, ym = ym,
       beta = drop(solve(crossprod(Z) + lambda * diag(ncol(Z)), crossprod(Z, y - ym))))
}
ridge_pred <- function(m, X) drop(scale(X, m$mu, m$s) %*% m$beta) + m$ym
pick_lambda <- function(X, y, groups, grid = c(1, 30, 100, 300, 1000, 3000), k = 5) {
  ug <- unique(groups); fold <- sample(rep_len(seq_len(k), length(ug)))[match(groups, ug)]
  mse <- sapply(grid, function(l) mean(sapply(seq_len(k), function(f) {
    m <- ridge_fit(X[fold != f, , drop = FALSE], y[fold != f], l)
    mean((y[fold == f] - ridge_pred(m, X[fold == f, , drop = FALSE]))^2)
  })))
  grid[which.min(mse)]
}

# ---- one component, one target season -----------------------------------------
correct_one <- function(sp, T) {
  d <- dat %>% mutate(.p = .data[[sp$proj]], .a = .data[[sp$act]]) %>%
    filter(is.finite(.p), is.finite(.a))
  train <- d %>% filter(target < T); test <- d %>% filter(target == T)
  if (nrow(train) < 100 || nrow(test) == 0) return(NULL)
  out <- test %>% transmute(mlbam_id, target, PA_act, actual = .a, model = .p)
  fit_set <- function(feats) {
    tr <- train %>% filter(if_all(all_of(feats), is.finite))
    te <- test  %>% filter(if_all(all_of(feats), is.finite))
    X  <- as.matrix(tr[, c(".p", feats)]); y <- tr$.a - tr$.p
    lam <- pick_lambda(X, y, tr$mlbam_id)
    m <- ridge_fit(X, y, lam)
    tibble(mlbam_id = te$mlbam_id, v = te$.p + ridge_pred(m, as.matrix(te[, c(".p", feats)])),
           lambda = lam, beta = list(setNames(m$beta, c(".p", feats))))
  }
  r0 <- fit_set(character(0)); r1 <- fit_set(FEAT_A)
  r2 <- if (have_path) fit_set(FEAT_B) else NULL
  keep <- Reduce(intersect, Filter(Negate(is.null), list(r0$mlbam_id, r1$mlbam_id, r2$mlbam_id)))
  out <- out %>% filter(mlbam_id %in% keep) %>%
    left_join(r0 %>% select(mlbam_id, recal = v), by = "mlbam_id") %>%
    left_join(r1 %>% select(mlbam_id, bt_speed = v), by = "mlbam_id")
  if (!is.null(r2)) out <- out %>% left_join(r2 %>% select(mlbam_id, bt_path = v), by = "mlbam_id")
  attr(out, "coef") <- list(speed = r1$beta[[1]], path = if (!is.null(r2)) r2$beta[[1]])
  out
}

targets <- intersect(c(2025L, 2026L), unique(dat$target))
rows <- list(); coefs <- list()
for (i in seq_len(nrow(SPEC))) for (T in targets) {
  o <- correct_one(SPEC[i, ], T)
  if (is.null(o)) next
  rows[[length(rows) + 1]] <- o %>% mutate(component = SPEC$name[i])
  coefs[[length(coefs) + 1]] <- tibble(component = SPEC$name[i], target = T,
                                       set = "bt_path", coef = list(attr(o, "coef")$path),
                                       set2 = "bt_speed", coef2 = list(attr(o, "coef")$speed))
}
if (length(rows) == 0) stop("Nothing to score: check that bat tracking covers targets 2025+.")
all_rows <- bind_rows(rows)
methods <- intersect(c("model", "recal", "bt_speed", "bt_path"), names(all_rows))

score <- function(x) map_dfr(methods, function(m) tibble(
  method = m, n = nrow(x),
  rmse = sqrt(weighted.mean((x[[m]] - x$actual)^2, x$PA_act)),
  bias = weighted.mean(x[[m]] - x$actual, x$PA_act),
  cor  = cor(x[[m]], x$actual)))
scores <- bind_rows(
  all_rows %>% group_by(component, target) %>% group_modify(~ score(.x)) %>% ungroup() %>%
    mutate(target = as.character(target)),
  all_rows %>% group_by(component) %>% group_modify(~ score(.x)) %>% ungroup() %>% mutate(target = "pooled"))

# ---- paired bootstrap: RMSE of each method minus RMSE of recal (positive = better) ----
boot_gain <- function(x, m, base = "recal") {
  ids <- unique(x$mlbam_id); idx <- split(seq_len(nrow(x)), x$mlbam_id)
  f <- function(rows) sqrt(weighted.mean((x[[base]][rows] - x$actual[rows])^2, x$PA_act[rows])) -
                      sqrt(weighted.mean((x[[m]][rows] - x$actual[rows])^2, x$PA_act[rows]))
  b <- replicate(N_BOOT, f(unlist(idx[sample(ids, replace = TRUE)], use.names = FALSE)))
  tibble(method = m, gain_vs_recal = f(seq_len(nrow(x))),
         lo95 = unname(quantile(b, 0.025)), hi95 = unname(quantile(b, 0.975)))
}
gains <- all_rows %>% group_by(component) %>%
  group_modify(~ map_dfr(setdiff(methods, c("model", "recal")), function(m) boot_gain(.x, m))) %>% ungroup()

scores <- scores %>% mutate(across(c(rmse, bias), ~ signif(.x, 4)), cor = round(cor, 3))
message("\nScores on hitters with prior-season bat tracking (PA-weighted):")
print(scores %>% filter(target == "pooled"), n = Inf)
message("\nBy target season:"); print(scores %>% filter(target != "pooled"), n = Inf)
message("\nGain in RMSE over 'recal' (positive = bat tracking helps; 95% player-clustered bootstrap):")
print(gains %>% mutate(across(c(gain_vs_recal, lo95, hi95), ~ signif(.x, 3))), n = Inf)

# Standardized coefficients of the last correction fitted (target 2026): direction of each effect
message("\nStandardized coefficients, target 2026 (change in residual per 1 sd of each predictor):")
for (cc in SPEC$name) {
  ct <- Filter(function(z) z$component == cc && z$target == max(targets), coefs)
  if (length(ct) == 0) next
  b <- ct[[1]]$coef[[1]]; if (is.null(b)) b <- ct[[1]]$coef2[[1]]
  cat(sprintf("  %-10s %s\n", cc, paste(sprintf("%s=%.3g", names(b), b), collapse = "  ")))
}
write_csv(scores, "output/battracking_residual_scores.csv")
write_csv(gains,  "output/battracking_residual_gains.csv")
message("\nCaveats: two target seasons only (trained on one and two seasons of residuals), ",
        "so a gain needs to be consistent across components and years to be believed.")
