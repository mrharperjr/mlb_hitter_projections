# Rscript run_war_origin.R <origin>   e.g. 2025 -> projects 2026 PA, wRAA and bat WAR
# Fits the rate model and the playing-time model through <origin>. Env as run_pt_origin.R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript run_war_origin.R <origin season>")
origin  <- as.integer(args[1])
chains  <- as.integer(Sys.getenv("BRMS_CHAINS", "4"))
iter    <- as.integer(Sys.getenv("BRMS_ITER", "1500"))
threads <- as.integer(Sys.getenv("BRMS_THREADS", "1"))
last    <- as.integer(Sys.getenv("LAST_SEASON", "2026"))
for (f in list.files("R", full.names = TRUE)) source(f)
dat <- load_all_data(seasons = 2015:last)
res <- run_war_origin(dat, origin, fit_args = list(chains = chains, iter = iter,
                                                   warmup = iter %/% 2, threads = threads))
dir.create("output", showWarnings = FALSE)
write_csv(res, sprintf("output/war_%d.csv", origin))
print(score_war(res), width = Inf)
