# Rscript combine_pt.R — scores every output/pt_<origin>.csv
for (f in list.files("R", full.names = TRUE)) source(f)
files <- list.files("output", pattern = "^pt_\\d{4}\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No output/pt_<origin>.csv files found")
res <- map_dfr(files, ~ readr::read_csv(.x, show_col_types = FALSE,
                                        col_types = readr::cols(fg_id = readr::col_character(),
                                                                .default = readr::col_guess())))
write_csv(res, "output/pt_players.csv")
for (m in c(50, 200)) {
  write_csv(score_pt(res, TRUE, m),  sprintf("output/pt_scores_by_year_prior%d.csv", m))
  write_csv(score_pt(res, FALSE, m), sprintf("output/pt_scores_overall_prior%d.csv", m))
  message("\nHitters with at least ", m, " PA last season:")
  print(score_pt(res, TRUE, m), width = Inf); print(score_pt(res, FALSE, m), width = Inf)
}

# Where does the bias live? By last season's PA bucket (and projected-vs-actual by bucket).
bins <- res %>% filter(pa1 >= 50) %>%
  mutate(prior_pa = cut(pa1, c(0, 150, 300, 450, 600, 800), include.lowest = TRUE)) %>%
  group_by(prior_pa) %>%
  summarise(n = n(), mean_actual = mean(pa_act), mean_proj = mean(pa_mean), median_proj = mean(pa_med),
            bias_mean = mean(pa_mean - pa_act), bias_median = mean(pa_med - pa_act),
            share_proj_over_750 = mean(hi95 > 750), actual_zero = mean(pa_act == 0),
            pred_zero = mean(p_zero), cover80 = mean(pa_act >= lo80 & pa_act <= hi80), .groups = "drop")
write_csv(bins, "output/pt_bias_by_prior_pa.csv"); print(bins, width = Inf)
