# =============================================================================
# test_walk_rate.R — small end-to-end test: project walk rate (uBB / n)
#
# Same plumbing as the full model (FanGraphs pull via baseballr, shared helper
# code, brms + CmdStan, results written to output/) but tiny, so GitHub problems
# show up in minutes instead of hours.
#
#   Train:  targets 2023, 2024, 2025 (features use only earlier seasons)
#   Test:   target 2026, hitters with >= 200 PA
#   Compare three projections:
#     last_year : last season's raw walk rate
#     eb        : 3-season weighted walk rate, regressed to the league mean
#     brms      : small hierarchical binomial model (needs CmdStan)
#
# Environment variables:  RUN_STAN = "true" (default) / "false" to skip brms
# =============================================================================
for (f in list.files("R", full.names = TRUE)) source(f)
suppressPackageStartupMessages(library(ggplot2))

SEASONS     <- 2021:2026
TEST_SEASON <- 2026L
TRAIN_TGTS  <- 2023:2025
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
prep <- function(x) x %>% mutate(z_rate = (qlogis(eb_rate) - mu) / sdv,
                                 age_c  = (age - 28) / 5)
train <- prep(train) %>% mutate(season_f = factor(target_season))
test  <- prep(test)  %>% mutate(season_f = as.character(TEST_SEASON - 1L))

# ---- 3. Model: small hierarchical binomial in brms ---------------------------
test <- test %>% mutate(act = ubb / n, proj_last = last_rate, proj_eb = eb_rate)

if (RUN_STAN) {
  fit <- brms::brm(
    ubb | trials(n) ~ z_rate + age_c + I(age_c^2) + (1 | fg_id) + (1 | season_f),
    data    = train,
    family  = binomial(),
    prior   = c(brms::set_prior("normal(0, 1)",   class = "b"),
                brms::set_prior("exponential(4)", class = "sd")),
    backend = "cmdstanr",
    chains  = 2, cores = 2, iter = 800, warmup = 400,
    control = list(adapt_delta = 0.95),
    seed    = 2027, refresh = 0,
    file    = file.path("fits", "test_walk_rate"),
    file_refit = "on_change"
  )
  print(summary(fit))

  # Expected walk rate (talent) and a predictive draw for the observed PA total.
  # ndraws cannot exceed the stored posterior draws (2 chains x 400 = 800 here).
  nd <- min(1000, brms::ndraws(fit))
  ep <- brms::posterior_epred(fit, newdata = test, ndraws = nd,
                              allow_new_levels = TRUE, sample_new_levels = "gaussian")
  pp <- brms::posterior_predict(fit, newdata = test, ndraws = nd,
                                allow_new_levels = TRUE, sample_new_levels = "gaussian")
  rate_ep <- sweep(ep, 2, test$n, "/")
  rate_pp <- sweep(pp, 2, test$n, "/")
  test$proj_brms <- colMeans(rate_ep)
  test$lo80 <- apply(rate_pp, 2, quantile, probs = 0.10)
  test$hi80 <- apply(rate_pp, 2, quantile, probs = 0.90)
}

# ---- 4. Score ----------------------------------------------------------------
score <- function(col) {
  tibble(method = col,
         rmse = sqrt(weighted.mean((test[[col]] - test$act)^2, test$n)),
         mae  = weighted.mean(abs(test[[col]] - test$act), test$n),
         cor  = cor(test[[col]], test$act))
}
methods <- c("proj_last", "proj_eb", if (RUN_STAN) "proj_brms")
scores  <- map_dfr(methods, score) %>%
  mutate(across(c(rmse, mae), ~ round(.x, 4)), cor = round(cor, 3))
print(scores)
if (RUN_STAN) {
  message(sprintf("80%% predictive interval coverage: %.1f%% (target ~80%%)",
                  100 * mean(test$act >= test$lo80 & test$act <= test$hi80)))
}

write_csv(test %>% select(-season_f), "output/test_walk_rate_projections.csv")
write_csv(scores, "output/test_walk_rate_scores.csv")

proj_cols <- intersect(c("proj_last", "proj_eb", "proj_brms"), names(test))
long <- test %>%
  select(name, act, all_of(proj_cols)) %>%
  pivot_longer(all_of(proj_cols), names_to = "method", values_to = "proj")
p <- ggplot(long, aes(proj, act)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.5) +
  facet_wrap(~ method) +
  labs(title = sprintf("%d walk rate: projected vs. actual", TEST_SEASON),
       x = "Projected BB rate", y = "Actual BB rate") +
  theme_minimal()
ggsave("output/test_walk_rate.png", p, width = 9, height = 3.5, dpi = 120)

message(sprintf("Done in %.1f minutes",
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
