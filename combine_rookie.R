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
