# =============================================================================
# compare_pa.R — our projected PA vs. ZiPS / Steamer projected PA
# =============================================================================
#   Rscript compare_pa.R
# Inputs: output/war_players.csv (combine_war.R) or output/pt_players.csv,
#         data/projections/<system>_<season>.csv (the same exports as compare_projections.R;
#         needs a PA column).
# Common set: hitters we project (>= 50 PA the year before) that every system also projected.
# Actual PA is 0 for hitters who did not play. Caveat: the systems see depth charts, injuries
# and contracts as of preseason; our model sees only prior-season PA and performance.
for (f in list.files("R", full.names = TRUE)) source(f)
N_BOOT <- 1000; set.seed(2027)
pf <- c("output/war_players.csv", "output/pt_players.csv"); pf <- pf[file.exists(pf)][1]
if (is.na(pf)) stop("Need output/war_players.csv or output/pt_players.csv")
ours <- readr::read_csv(pf, show_col_types = FALSE,
                        col_types = readr::cols(fg_id = readr::col_character(), .default = readr::col_guess())) %>%
  transmute(fg_id, target, model = pa_mean, last_year = base_last, wavg = base_w,
            actual = if ("pa_target" %in% names(.)) pa_target else pa_act)
files <- list.files("data/projections", pattern = "^[A-Za-z0-9]+_\\d{4}\\.csv$", full.names = TRUE)
ext <- map_dfr(files, function(p) {
  b <- sub("\\.csv$", "", basename(p), ignore.case = TRUE)
  raw <- readr::read_csv(p, show_col_types = FALSE, col_types = readr::cols(.default = readr::col_character()))
  tibble(fg_id = as.character(get_col(raw, c("PlayerId", "playerid", "playerId", "IDfg"))),
         system = tolower(sub("_\\d{4}$", "", b)), target = as.integer(sub("^.*_(\\d{4})$", "\\1", b)),
         pa = to_num(get_col(raw, "PA", required = FALSE)))
}) %>% filter(!is.na(fg_id), !is.na(pa)) %>% distinct(fg_id, target, system, .keep_all = TRUE) %>%
  tidyr::pivot_wider(names_from = system, values_from = pa)
systems <- setdiff(names(ext), c("fg_id", "target"))
if (length(systems) == 0) stop("No PA column found in the projection files")
d <- ours %>% inner_join(ext, by = c("fg_id", "target")) %>% filter(if_all(all_of(systems), ~ !is.na(.x)))
d$systems_mean <- rowMeans(d[, systems]); d$blend_all <- rowMeans(d[, c("model", systems)])
for (s in systems) d[[paste0("blend_", s)]] <- rowMeans(d[, c("model", s)])   # model + one system
meths <- c("model", systems, "systems_mean", "blend_all", paste0("blend_", systems), "last_year", "wavg")
sc <- function(x) map_dfr(meths, ~ tibble(method = .x, n = nrow(x),
  rmse = sqrt(mean((x[[.x]] - x$actual)^2)), mae = mean(abs(x[[.x]] - x$actual)),
  bias = mean(x[[.x]] - x$actual), cor = cor(x[[.x]], x$actual)))
scores <- bind_rows(d %>% group_by(target) %>% group_modify(~ sc(.x)) %>% ungroup() %>% mutate(target = as.character(target)),
                    sc(d) %>% mutate(target = "pooled"))
ids <- unique(d$fg_id); idx <- split(seq_len(nrow(d)), d$fg_id)
paired <- map_dfr(setdiff(meths, "model"), function(m) {
  f <- function(r) sqrt(mean((d[[m]][r] - d$actual[r])^2)) - sqrt(mean((d$model[r] - d$actual[r])^2))
  b <- replicate(N_BOOT, f(unlist(idx[sample(ids, replace = TRUE)], use.names = FALSE)))
  tibble(versus = m, model_rmse_advantage = f(seq_len(nrow(d))), lo95 = unname(quantile(b, .025)), hi95 = unname(quantile(b, .975)))
})
scores <- scores %>% mutate(across(c(rmse, mae, bias), ~ round(.x, 1)), cor = round(cor, 3))
print(scores %>% filter(target == "pooled"), n = Inf)
message("\nModel RMSE advantage in PA (positive = model closer; 95% player-clustered bootstrap):")
print(paired %>% mutate(across(where(is.numeric), ~ round(.x, 1))), n = Inf)
write_csv(scores, "output/pa_comparison_scores.csv"); write_csv(paired, "output/pa_comparison_paired.csv")
