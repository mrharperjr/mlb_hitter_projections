# Rscript combine_war.R — scores every output/war_<origin>.csv
for (f in list.files("R", full.names = TRUE)) source(f)
files <- list.files("output", pattern = "^war_\\d{4}\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No output/war_<origin>.csv files found")
res <- map_dfr(files, ~ readr::read_csv(.x, show_col_types = FALSE,
                                        col_types = readr::cols(fg_id = readr::col_character(),
                                                                .default = readr::col_guess())))
write_csv(res, "output/war_players.csv")
for (m in c(0, 200)) {
  message("\nHitters with at least ", m, " PA in the target season:")
  write_csv(score_war(res, TRUE, m),  sprintf("output/war_scores_by_year_pa%d.csv", m))
  write_csv(score_war(res, FALSE, m), sprintf("output/war_scores_overall_pa%d.csv", m))
  print(score_war(res, TRUE, m), width = Inf); print(score_war(res, FALSE, m), width = Inf)
}
# Bias by projected WAR bucket: where do the errors live?
b <- res %>% mutate(bucket = cut(war_mean, c(-Inf, 0, 1, 2, 3, Inf))) %>%
  group_by(bucket) %>% summarise(n = n(), proj = mean(war_mean), actual = mean(war_act),
                                 bias = mean(war_mean - war_act), .groups = "drop")
write_csv(b, "output/war_bias_by_bucket.csv"); print(b)
