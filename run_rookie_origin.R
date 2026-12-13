# Rscript run_rookie_origin.R <origin>   e.g. 2024 -> fits through 2024, projects 2025 debutants
# Env: BRMS_CHAINS (4), BRMS_ITER (1500), BRMS_THREADS (1), LAST_SEASON (2026)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript run_rookie_origin.R <origin season>")
origin  <- as.integer(args[1])
chains  <- as.integer(Sys.getenv("BRMS_CHAINS", "4"))
iter    <- as.integer(Sys.getenv("BRMS_ITER", "1500"))
threads <- as.integer(Sys.getenv("BRMS_THREADS", "1"))
last    <- as.integer(Sys.getenv("LAST_SEASON", "2026"))
for (f in list.files("R", full.names = TRUE)) source(f)
# Rookie-class effects are mostly luck and selection, not a persistent league level, so
# project with a fresh draw of the season effect (mean 0) instead of carrying the last
# class forward. Override with ROOKIE_SEASON_EFFECT=latest to compare.
Sys.setenv(SEASON_EFFECT = Sys.getenv("ROOKIE_SEASON_EFFECT", "new"))

dat <- load_all_data(seasons = 2015:last)
mp  <- milb_player_features(load_milb(2015:last))
res <- run_rookie_origin(dat, mp, origin, ndraws = 1000,
                         fit_args = list(chains = chains, iter = iter,
                                         warmup = iter %/% 2, threads = threads))
dir.create("output", showWarnings = FALSE)
write_csv(res, sprintf("output/rookie_%d.csv", origin))
print(score_rookie(res), width = Inf)
