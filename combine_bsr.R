# Rscript combine_bsr.R — scores every output/bsr_<origin>.csv (hitters with >= 200 PA in the target season)
for (f in list.files("R", full.names = TRUE)) source(f)
files <- list.files("output", pattern = "^bsr_\\d{4}\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No output/bsr_<origin>.csv files found")
res <- map_dfr(files, ~ readr::read_csv(.x, show_col_types = FALSE,
                                        col_types = readr::cols(fg_id = readr::col_character(), .default = readr::col_guess())))
write_csv(res, "output/bsr_players.csv")
for (m in c(200, 50)) {
  write_csv(score_bsr(res, TRUE, m),  sprintf("output/bsr_scores_by_year_pa%d.csv", m))
  write_csv(score_bsr(res, FALSE, m), sprintf("output/bsr_scores_overall_pa%d.csv", m))
  message("\nHitters with at least ", m, " PA in the target season:")
  print(score_bsr(res, TRUE, m), width = Inf); print(score_bsr(res, FALSE, m), width = Inf)
}
b <- res %>% filter(PA_act >= 200, is.finite(act600)) %>% mutate(bucket = cut(bsr600, c(-Inf, -2, -0.5, 0.5, 2, Inf))) %>%
  group_by(bucket) %>% summarise(n = n(), proj = mean(bsr600), actual = mean(act600), bias = mean(bsr600 - act600), .groups = "drop")
write_csv(b, "output/bsr_bias_by_bucket.csv"); print(b)
