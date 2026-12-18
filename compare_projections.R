# =============================================================================
# compare_projections.R — our projections vs. ZiPS / Steamer (or any system)
# =============================================================================
#   Rscript compare_projections.R [design]          (default design: slope_nopl_bb)
#
# Inputs
#   output/backtest_players.csv   from combine_backtest.R (our backtest projections)
#   data/projections/<system>_<season>.csv
#       one CSV per system and target season, exported from FanGraphs, e.g.
#       steamer_2024.csv, zips_2024.csv. See data/projections/README.md.
#
# Basis: for target season T, every method uses information available BEFORE T:
#   * our model and Marcel are fit/computed from data through T-1 only;
#   * the external files are the PRESEASON projections for season T.
# Evaluation: hitters with >= 200 actual PA in T, on the hitters that ALL systems
# projected (the "common set"), so every method is scored on the same players.
#
# Caveats (also printed at the end):
#   * Preseason projections also use offseason news (trades, playing-time
#     expectations) that our data-only model does not see.
#   * Our wRC+ is evaluated at the park the player actually played in; the
#     external systems project at their assumed park. That favors us slightly.
#   * Rookies without an MLB history are not in our backtest, so the common set
#     is veterans only.
for (f in list.files("R", full.names = TRUE)) source(f)

args         <- commandArgs(trailingOnly = TRUE)
design_name  <- if (length(args) >= 1) args[1] else Sys.getenv("DESIGN", "slope_nopl_bb")
players_file <- Sys.getenv("PLAYERS_FILE", "output/backtest_players.csv")
proj_dir     <- Sys.getenv("PROJ_DIR", "data/projections")
N_BOOT       <- 2000

if (!file.exists(players_file)) {
  stop("Missing ", players_file, ". Run combine_backtest.R (or put the backtest-results ",
       "artifact in output/).", call. = FALSE)
}
files <- list.files(proj_dir, pattern = "^[A-Za-z0-9]+_\\d{4}\\.csv$", full.names = TRUE)
if (length(files) == 0) {
  stop("No projection files in ", proj_dir, ". Export them from FanGraphs and name them ",
       "<system>_<season>.csv (for example steamer_2024.csv). See ",
       file.path(proj_dir, "README.md"), call. = FALSE)
}

# ---- Our projections ----------------------------------------------------------
all_ours <- readr::read_csv(
  players_file, show_col_types = FALSE,
  col_types = readr::cols(fg_id = readr::col_character(),
                          mlbam_id = readr::col_character(),
                          .default = readr::col_guess()))
if (!design_name %in% all_ours$design) {
  stop("Design '", design_name, "' not in ", players_file, ". Available: ",
       paste(unique(all_ours$design), collapse = ", "), call. = FALSE)
}
ours <- all_ours %>%
  filter(design == design_name) %>%
  transmute(fg_id, name, target, PA_act, wrc_act,
            model = wrc_med, marcel = marcel_wrc, lo80 = pred_lo80, hi80 = pred_hi80)

# ---- External projections -----------------------------------------------------
read_proj_file <- function(path) {
  base   <- sub("\\.csv$", "", basename(path), ignore.case = TRUE)
  system <- tolower(sub("_\\d{4}$", "", base))
  season <- as.integer(sub("^.*_(\\d{4})$", "\\1", base))
  raw <- readr::read_csv(path, show_col_types = FALSE,
                         col_types = readr::cols(.default = readr::col_character()))
  tibble(
    fg_id    = as.character(get_col(raw, c("PlayerId", "playerid", "playerId", "IDfg"))),
    system   = system,
    target   = season,
    proj_wrc = to_num(get_col(raw, c("wRC+", "wRC_plus", "wRCplus")))
  ) %>% filter(!is.na(fg_id), !is.na(proj_wrc))
}
ext <- map_dfr(files, read_proj_file) %>% distinct(fg_id, target, system, .keep_all = TRUE)
systems <- sort(unique(ext$system))
message("Projection systems found: ", paste(systems, collapse = ", "))
print(ext %>% count(system, target))

# Only compare in seasons where EVERY system has a file
ok_targets <- ext %>% distinct(system, target) %>% count(target) %>%
  filter(n == length(systems)) %>% pull(target)
if (length(ok_targets) == 0) stop("No season has a file for every system.", call. = FALSE)

ext_wide <- ext %>% select(fg_id, target, system, proj_wrc) %>%
  tidyr::pivot_wider(names_from = system, values_from = proj_wrc)

dat <- ours %>% filter(target %in% ok_targets) %>%
  left_join(ext_wide, by = c("fg_id", "target"))

message("\nMatch rate (our hitters with a projection from each system):")
print(dat %>% group_by(target) %>%
        summarise(n_ours = n(), across(all_of(systems), ~ sum(!is.na(.x)), .names = "n_{.col}"),
                  .groups = "drop"))

common <- dat %>% filter(if_all(all_of(systems), ~ !is.na(.x)))
message(sprintf("\nCommon set: %d hitter-seasons (%d distinct hitters) in seasons %s",
                nrow(common), n_distinct(common$fg_id), paste(sort(unique(common$target)), collapse = ", ")))
if (nrow(common) < 50) stop("Too few matched hitters; check that PlayerId matches.", call. = FALSE)

# ---- Derived methods ----------------------------------------------------------
# (a) *_adj: each method minus its own pooled PA-weighted mean error on the common
#     set. A DIAGNOSTIC, not a forecast (it uses the answers): it separates "ranks
#     hitters well" from "has the right overall level". Hitters who reach 200 PA are
#     a selected group, so a system that projects everyone can run high on them.
# (b) blend_*: simple average of our model with one system, and with all systems.
#     Needs no fitting, so it is a fair out-of-sample test.
base_methods <- c("model", "marcel", systems)
for (m in base_methods) {
  b <- weighted.mean(common[[m]] - common$wrc_act, common$PA_act)
  common[[paste0(m, "_adj")]] <- common[[m]] - b
}
for (s in systems) common[[paste0("blend_", s)]] <- (common$model + common[[s]]) / 2
if (length(systems) > 1) {
  common$blend_all <- rowMeans(common[, c("model", systems)])
  common$systems_only <- rowMeans(common[, systems])       # no model: the industry consensus
}
extra   <- c(if (length(systems) > 1) c("blend_all", "systems_only"),
             paste0("blend_", systems), paste0(base_methods, "_adj"))

# ---- Scores -------------------------------------------------------------------
methods <- c(base_methods, extra)
score_methods <- function(d) {
  map_dfr(methods, function(m) {
    tibble(method = m, n = nrow(d),
           rmse = sqrt(weighted.mean((d[[m]] - d$wrc_act)^2, d$PA_act)),
           mae  = weighted.mean(abs(d[[m]] - d$wrc_act), d$PA_act),
           bias = weighted.mean(d[[m]] - d$wrc_act, d$PA_act),
           cor  = cor(d[[m]], d$wrc_act))
  })
}
by_year <- map_dfr(sort(unique(common$target)), function(t) {
  score_methods(filter(common, target == t)) %>% mutate(target = as.character(t), .before = 1)
})
pooled <- score_methods(common) %>% mutate(target = "pooled", .before = 1)
scores <- bind_rows(by_year, pooled) %>%
  mutate(across(c(rmse, mae, bias), ~ round(.x, 2)), cor = round(cor, 3))
print(scores, n = Inf)

# Our own 80% predictive-interval coverage on the common set
message(sprintf("\nOur 80%% predictive interval coverage on the common set: %.1f%%",
                100 * mean(common$wrc_act >= common$lo80 & common$wrc_act <= common$hi80)))

# ---- Paired comparison: is our model closer than each rival? --------------------
# advantage > 0 means our model had the smaller absolute error. Hitters repeat across
# seasons, so the bootstrap resamples whole players.
paired <- map_dfr(setdiff(c(base_methods, extra), c("model", "model_adj")), function(s) {
  adv <- abs(common$wrc_act - common[[s]]) - abs(common$wrc_act - common$model)
  idx <- split(seq_along(adv), common$fg_id)
  set.seed(1)
  boots <- replicate(N_BOOT, {
    pick <- sample(names(idx), length(idx), replace = TRUE)
    mean(adv[unlist(idx[pick], use.names = FALSE)])
  })
  tibble(versus = s, n = length(adv),
         model_closer_pct = round(100 * mean(adv > 0), 1),
         mean_abs_error_advantage = round(mean(adv), 2),
         ci95_lo = round(unname(quantile(boots, 0.025)), 2),
         ci95_hi = round(unname(quantile(boots, 0.975)), 2))
})
message("\nPaired comparison (positive = our model closer to the actual wRC+). ",
        "Negative against blend_* / *_adj means that method beat our model alone.")
print(paired)

dir.create("output", showWarnings = FALSE)
write_csv(scores, "output/projection_comparison_scores.csv")
write_csv(paired, "output/projection_comparison_paired.csv")

message("\nReminders: preseason systems also use offseason news we do not see; we are ",
        "scored at the actual park; rookies are excluded. A difference whose 95% interval ",
        "contains 0 is a tie.")

# =============================================================================
# Component comparison: K%, BB%, HR per 600 PA (when the exported files have them)
# =============================================================================
# Accepted columns in each CSV: "K%", "BB%", and either "HR%" or "HR" together with "PA"
# (HR per 600 PA = 600 * HR / PA). Files without them are skipped for that component.
# Note: our rates are per plate appearance less IBB and sacrifice bunts, the exported ones
# per PA, a relative difference of about 1%. Compare systems with each other first.
read_comp_file <- function(path) {
  base   <- sub("\\.csv$", "", basename(path), ignore.case = TRUE)
  raw <- readr::read_csv(path, show_col_types = FALSE,
                         col_types = readr::cols(.default = readr::col_character()))
  g <- function(...) get_col(raw, c(...), required = FALSE)
  hr_pct <- as_frac(g("HR%", "HR_pct"))
  hr_cnt <- to_num(g("HR")); pa <- to_num(g("PA"))
  tibble(
    fg_id  = as.character(g("PlayerId", "playerid", "playerId", "IDfg")),
    system = tolower(sub("_\\d{4}$", "", base)),
    target = as.integer(sub("^.*_(\\d{4})$", "\\1", base)),
    k      = as_frac(g("K%", "K_pct")),
    bb     = as_frac(g("BB%", "BB_pct")),
    hr600  = ifelse(!is.na(hr_pct), 600 * hr_pct, 600 * hr_cnt / pa)
  ) %>% filter(!is.na(fg_id))
}
ext_c <- tryCatch(map_dfr(files, read_comp_file) %>% distinct(fg_id, target, system, .keep_all = TRUE),
                  error = function(e) { message("\nComponent files not readable: ", conditionMessage(e)); NULL })

if (!is.null(ext_c) && nrow(ext_c) > 0) {
  our_c <- all_ours %>% filter(design == design_name)
  if (all(c("n_act", "ibb_act") %in% names(our_c))) {
    # Put our numbers on the exported files' basis: per PA, with IBB counted in BB%.
    message("\nComponents converted to a per-PA basis (BB% includes IBB), using n_act and ibb_act.")
    r <- our_c$n_act / our_c$PA_act
    our_c <- our_c %>% mutate(k_pct = k_pct * r, k_act = k_act * r,
                              bb_pct = bb_pct * n_act / PA_act,
                              bb_act = (bb_act * n_act + ibb_act) / PA_act,
                              hr_per600 = hr_per600 * r, hr600_act = hr600_act * r)
    # The model projects BB excluding IBB. Add each hitter's own actual IBB rate to every
    # method equally by adding it to the model here (the same shift is applied to the
    # actual), so the comparison isolates unintentional walks, not who was walked on purpose.
    our_c <- our_c %>% mutate(bb_pct = bb_pct + ibb_act / PA_act)
  } else {
    message("\nNo n_act/ibb_act in the backtest output: component rates are on slightly different ",
            "denominators (per n vs per PA, BB without IBB). Rerun the Backtest for the exact comparison.")
  }
  our_c <- our_c %>%
    transmute(fg_id, target, PA_act, model_k = k_pct, model_bb = bb_pct, model_hr600 = hr_per600,
              act_k = k_act, act_bb = bb_act, act_hr600 = hr600_act)
  comp_players <- list()
  comp_rows <- map_dfr(c("k", "bb", "hr600"), function(cc) {
    w <- ext_c %>% filter(!is.na(.data[[cc]])) %>%
      select(fg_id, target, system, value = all_of(cc)) %>%
      tidyr::pivot_wider(names_from = system, values_from = value)
    sys <- intersect(systems, names(w))
    if (length(sys) == 0) { message("\nNo ", cc, " column found in the files; skipped."); return(NULL) }
    d <- our_c %>% filter(target %in% ok_targets) %>%
      inner_join(w, by = c("fg_id", "target")) %>%
      filter(if_all(all_of(sys), ~ !is.na(.x)), PA_act >= 200)
    d$model <- d[[paste0("model_", cc)]]; d$actual <- d[[paste0("act_", cc)]]
    comp_players[[cc]] <<- d %>% transmute(component = cc, fg_id, target, PA_act, actual, model = model,
                                           across(all_of(sys)))
    if (length(sys) > 1) d$systems_mean <- rowMeans(d[, sys])
    d$blend_all <- rowMeans(d[, c("model", sys)])
    meths <- c("model", sys, if (length(sys) > 1) "systems_mean", "blend_all")
    map_dfr(meths, function(m) {
      tibble(component = cc, method = m, n = nrow(d),
             rmse = sqrt(weighted.mean((d[[m]] - d$actual)^2, d$PA_act)),
             bias = weighted.mean(d[[m]] - d$actual, d$PA_act),
             cor  = cor(d[[m]], d$actual))
    })
  })
  if (nrow(comp_rows) > 0) {
    message("\nComponent comparison (PA-weighted, hitters with >= 200 PA, same hitters for every method):")
    comp_rows <- comp_rows %>% mutate(across(c(rmse, bias), ~ signif(.x, 4)), cor = round(cor, 3))
    print(comp_rows, n = Inf)
    write_csv(comp_rows, "output/projection_comparison_components.csv")
    ages <- all_ours %>% filter(design == design_name) %>% distinct(fg_id, target, age)
    write_csv(bind_rows(comp_players) %>% left_join(ages, by = c("fg_id", "target")),
              "output/projection_comparison_players.csv")   # one row per hitter-season-component
  }
}
