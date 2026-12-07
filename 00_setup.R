# One-time setup -------------------------------------------------------------
install.packages(c("dplyr", "tidyr", "purrr", "tibble", "readr", "ggplot2",
                   "brms", "baseballr"))

# cmdstanr (brms backend) — not on CRAN
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                       getOption("repos")))
cmdstanr::check_cmdstan_toolchain(fix = TRUE)
cmdstanr::install_cmdstan(cores = 4)
