# =============================================================================
# test_walk_rate.R — small end-to-end test: project walk rate (uBB / n)
#
# Same plumbing as the full model (FanGraphs pull via baseballr, shared helper
# code, brms + CmdStan, results written to output/) but small, so GitHub problems
# show up quickly.
#
#   Train:  targets 2017-2025 (features use only earlier seasons)
#   Test:   target 2026, hitters with >= 200 PA
#   Projections compared:
#     last_year       : last season's raw walk rate
#     eb              : 3-season weighted walk rate, regressed to the league mean
#     brms_v1         : slope on the eb rate + player effect + season effect
#     brms_off        : eb rate as an OFFSET (slope fixed at 1) + age + season
#                       effect; the model only learns adjustments to eb
#     brms_off_player : brms_off + player effect
#     brms_off_bb     : brms_off with a beta-binomial likelihood (wider intervals)
#   The scores table also reports bias (mean projected - actual), which shows
#   whether a shift in the league walk rate is hurting a method.
#
# Environment variables:  RUN_STAN = "true" (default) / "false" to skip brms
# =============================================================================
for (f in list.files("R", full.names = TRUE)) source(f)
suppressPackageStartupMessages(library(ggplot2))

SEASONS     <- 2015:2026
TEST_SEASON <- 2026L
TRAIN_TGTS  <- 2017:2025
MIN_PA_EVAL <- 200
WEIGHTS     <- c(1.0, 0.8, 0.6)             # seasons t-1, t-2, t-3
RUN_STAN    <- tolower(Sys.getenv("RUN_STAN", "true")) == "true"

dir.create("data",   showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)
dir.create("fits",   showWarnings = FALSE)
t0 <- Sys.time()

# ---- 1. Data: FanGraphs (cached in data/, shared with the full pipeline) ------
fg <- map_dfr(SEASONS, function(yr) {
  path <- file.path("data", sprintf("fg_%d.rds", yr))
  if (file.exists(path)) { message("Using cached ", path); return(readRDS(path)) }
  message("Pulling FanGraphs ", yr)
  x <- get_fg_season(yr)
  saveRDS(x, path)
  Sys.sleep(1)
  x
})
if (nrow(fg) == 0) stop("FanGraphs returned no rows")

d <- derive_counts(fg) %>%
  transmute(season, fg_id, name, age, PA, n = as.integer(n), ubb = as.integer(ubb))

message("Rows per season:")
print(count(d, season))
stopifnot(all(SEASONS %in% d$season))

# ---- 2. Features: regressed, weighted walk rate from prior seasons ------------
# Beta-binomial method-of-moments estimate of the league mean (m) and prior
# strength (k, in PA) from the seasons before the target.
bb_prior <- function(h, min_n = 100) {
  h <- h %>% filter(n >= min_n)
  m <- sum(h$ubb) / sum(h$n)
  p <- h$ubb / h$n
  v_obs   <- sum(h$n * (p - m)^2) / sum(h$n)
  v_noise <- m * (1 - m) * nrow(h) / sum(h$n)
  tau2    <- max(v_obs - v_noise, 1e-8)
  list(m = m, k = max(m * (1 - m) / tau2 - 1, 1))
}

build_bb <- function(d, target, min_pa = 50) {
  hist <- d %>% filter(season < target)
  pr   <- bb_prior(hist)
  feats <- hist %>%
    filter(season >= target - length(WEIGHTS)) %>%
    mutate(w = WEIGHTS[target - season]) %>%
    arrange(fg_id, desc(season)) %>%
    group_by(fg_id) %>%
    summarise(name = first(name),
              age = first(age) + (target - first(season)),
              last_rate = first(ubb / n),
              w_ubb = sum(w * ubb), w_n = sum(w * n), .groups = "drop") %>%
    mutate(eb_rate = (w_ubb + pr$k * pr$m) / (w_n + pr$k),
           target_season = target)
  actual <- d %>% filter(season == target, PA >= min_pa) %>%
    select(fg_id, PA, n, ubb)
  inner_join(feats, actual, by = "fg_id") %>%
    mutate(across(c(n, ubb), as.integer))
}

train <- map_dfr(TRAIN_TGTS, ~ build_bb(d, .x))
test  <- build_bb(d, TEST_SEASON, min_pa = MIN_PA_EVAL)
message(sprintf("Training rows: %d | test hitters: %d", nrow(train), nrow(test)))
if (nrow(test) == 0) stop("No test hitters for ", TEST_SEASON,
                          " — is the season complete on FanGraphs?")

mu <- mean(qlogis(train$eb_rate)); sdv <- sd(qlogis(train$eb_rate))
prep <- function(x) x %>% mutate(lo_eb  = qlogis(eb_rate),
                                 z_rate = (lo_eb - mu) / sdv,
                                 age_c  = (age - 28) / 5)
train <- prep(train) %>% mutate(season_f = factor(target_season))
# The test season is an UNSEEN level: brms draws its season effect from the
# fitted season-to-season spread, instead of reusing last year's effect.
test  <- prep(test)  %>% mutate(season_f = as.character(TEST_SEASON))

test <- test %>% mutate(act = ubb / n, proj_last = last_rate, proj_eb = eb_rate)

# ---- 3. Models: small hierarchical binomials in brms -------------------------
VARIANTS <- list(
  brms_v1         = list(fam = binomial(),
                         f = ubb | trials(n) ~ z_rate + age_c + I(age_c^2) +
                               (1 | fg_id) + (1 | season_f)),
  brms_off        = list(fam = binomial(),
                         f = ubb | trials(n) ~ offset(lo_eb) + age_c + I(age_c^2) +
                               (1 | season_f)),
  brms_off_player = list(fam = binomial(),
                         f = ubb | trials(n) ~ offset(lo_eb) + age_c + I(age_c^2) +
                               (1 | fg_id) + (1 | season_f)),
  # Same as brms_off, but beta-binomial: extra variation beyond binomial luck,
  # aimed at the too-narrow predictive intervals (coverage was 61-71%).
  brms_off_bb     = list(fam = brms::beta_binomial(),
                         f = ubb | trials(n) ~ offset(lo_eb) + age_c + I(age_c^2) +
                               (1 | season_f))
)

if (RUN_STAN) {
  for (nm in names(VARIANTS)) {
    message("\n---- Fitting ", nm, " ----")
    fit <- brms::brm(
      VARIANTS[[nm]]$f,
      data    = train,
      family  = VARIANTS[[nm]]$fam,
      prior   = c(brms::set_prior("normal(0, 1)",   class = "b"),
                  brms::set_prior("exponential(4)", class = "sd")),
      backend = "cmdstanr",
      chains  = 2, cores = 2, iter = 800, warmup = 400,
      control = list(adapt_delta = 0.95),
      seed    = 2027, refresh = 0,
      file    = file.path("fits", paste0("test_", nm)),
      file_refit = "on_change"
    )
    print(summary(fit))

    # ndraws cannot exceed the stored posterior draws (2 chains x 400 = 800)
    ndr <- min(1000, brms::ndraws(fit))
    ep <- brms::posterior_epred(fit, newdata = test, ndraws = ndr,
                                allow_new_levels = TRUE, sample_new_levels = "gaussian")
    pp <- brms::posterior_predict(fit, newdata = test, ndraws = ndr,
                                  allow_new_levels = TRUE, sample_new_levels = "gaussian")
    rate_pp <- sweep(pp, 2, test$n, "/")
    test[[paste0("proj_", nm)]] <- colMeans(sweep(ep, 2, test$n, "/"))
    test[[paste0("lo80_", nm)]] <- apply(rate_pp, 2, quantile, probs = 0.10)
    test[[paste0("hi80_", nm)]] <- apply(rate_pp, 2, quantile, probs = 0.90)
  }
}

# ---- 4. Score ----------------------------------------------------------------
score <- function(col) {
  tibble(method = sub("^proj_", "", col),
         rmse = sqrt(weighted.mean((test[[col]] - test$act)^2, test$n)),
         mae  = weighted.mean(abs(test[[col]] - test$act), test$n),
         cor  = cor(test[[col]], test$act),
         bias = weighted.mean(test[[col]] - test$act, test$n))
}
proj_cols <- grep("^proj_", names(test), value = TRUE)
scores <- map_dfr(proj_cols, score) %>%
  mutate(across(c(rmse, mae, bias), ~ round(.x, 4)), cor = round(cor, 3))
print(scores, n = Inf)

if (RUN_STAN) {
  for (nm in names(VARIANTS)) {
    cov80 <- mean(test$act >= test[[paste0("lo80_", nm)]] &
                  test$act <= test[[paste0("hi80_", nm)]])
    message(sprintf("%s: 80%% predictive interval coverage %.1f%% (target ~80%%)",
                    nm, 100 * cov80))
  }
}

write_csv(test %>% select(-season_f), "output/test_walk_rate_projections.csv")
write_csv(scores, "output/test_walk_rate_scores.csv")

long <- test %>%
  select(name, act, all_of(proj_cols)) %>%
  pivot_longer(all_of(proj_cols), names_to = "method", values_to = "proj") %>%
  mutate(method = sub("^proj_", "", method))
p <- ggplot(long, aes(proj, act)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.5) +
  facet_wrap(~ method, nrow = 1) +
  labs(title = sprintf("%d walk rate: projected vs. actual", TEST_SEASON),
       x = "Projected BB rate", y = "Actual BB rate") +
  theme_minimal()
ggsave("output/test_walk_rate.png", p, width = 14, height = 3.5, dpi = 120)

message(sprintf("Done in %.1f minutes",
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
