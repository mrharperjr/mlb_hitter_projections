# Rscript combine_rookie.R — scores every output/rookie_<origin>.csv
for (f in list.files("R", full.names = TRUE)) source(f)
files <- list.files("output", pattern = "^rookie_\\d{4}\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No output/rookie_<origin>.csv files found")
res <- map_dfr(files, ~ readr::read_csv(.x, show_col_types = FALSE,
                                        col_types = readr::cols(fg_id = readr::col_character(),
                                                                mlbam_id = readr::col_character(),
                                                                .default = readr::col_guess())))
write_csv(res, "output/rookie_players.csv")
by_year <- score_rookie(res, TRUE); overall <- score_rookie(res, FALSE)
write_csv(by_year, "output/rookie_scores_by_year.csv"); write_csv(overall, "output/rookie_scores_overall.csv")
print(by_year, width = Inf); print(overall, width = Inf)

# Paired comparison with a bootstrap over rookies (each appears once).
# advantage > 0 = our model had the smaller absolute error.
set.seed(1)
paired <- map_dfr(c("base_wrc", "base_lm"), function(b) {
  ok  <- !is.na(res[[b]])
  adv <- abs(res$wrc_act - res[[b]])[ok] - abs(res$wrc_act - res$wrc_med)[ok]
  bs  <- replicate(2000, mean(sample(adv, length(adv), replace = TRUE)))
  tibble(versus = sub("base_", "", b), n = length(adv),
         model_closer_pct = round(100 * mean(adv > 0), 1),
         mean_abs_error_advantage = round(mean(adv), 2),
         ci95_lo = round(unname(quantile(bs, 0.025)), 2),
         ci95_hi = round(unname(quantile(bs, 0.975)), 2))
})
print(paired); write_csv(paired, "output/rookie_paired.csv")
