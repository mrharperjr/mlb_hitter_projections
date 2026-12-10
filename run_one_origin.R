# =============================================================================
# run_one_origin.R — fit + score ONE backtest origin from the command line.
#   Rscript run_one_origin.R 2023
# Settings can be overridden with environment variables:
#   BRMS_CHAINS (4), BRMS_ITER (1500), BRMS_THREADS (1), LAST_SEASON (2026)
#   PLAYER_RE ("false"), USE_OFFSET ("false"), BETA_BINOMIAL ("true"),
#   FEATURES ("all"; or lag, decisions, contact, damage, speed, a+b, -a)
#                                              — model design, see R/03_model.R
# Writes output/backtest_<origin>_<design>.csv
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript run_one_origin.R <origin season>")
origin <- as.integer(args[1])

chains  <- as.integer(Sys.getenv("BRMS_CHAINS", "4"))
iter    <- as.integer(Sys.getenv("BRMS_ITER", "1500"))
threads <- as.integer(Sys.getenv("BRMS_THREADS", "1"))
last    <- as.integer(Sys.getenv("LAST_SEASON", "2026"))

for (f in list.files("R", full.names = TRUE)) source(f)

t0  <- Sys.time()
dat <- load_all_data(seasons = 2015:last)
res <- run_one_origin(
  dat, origin, ndraws = 1000,
  fit_args = list(chains = chains, iter = iter, warmup = iter %/% 2, threads = threads)
)

dir.create("output", showWarnings = FALSE)
write_csv(res, sprintf("output/backtest_%d_%s.csv", origin, design_tag()))
print(score_backtest(res), width = Inf)
print(score_components(res), width = Inf, n = Inf)
message(sprintf("Origin %d finished in %.1f minutes",
                origin, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
