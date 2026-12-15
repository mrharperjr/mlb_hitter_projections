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
