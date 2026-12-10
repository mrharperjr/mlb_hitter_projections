# =============================================================================
# run_projection.R — fit on all data through 2026 and project 2027 wRC+
# =============================================================================
for (f in list.files("R", full.names = TRUE)) source(f)
library(ggplot2)

ORIGIN <- 2026

dat    <- load_all_data(seasons = 2015:ORIGIN)
d      <- dat$d
priors <- estimate_priors(d)
print(priors, n = Inf)                     # learned league means and shrinkage k

tr  <- make_training(d, ORIGIN, priors)
dir.create("fits", showWarnings = FALSE)
fit <- fit_model(tr$data, chains = 4, iter = 2000, warmup = 1000,
                 threads = as.integer(Sys.getenv("BRMS_THREADS", "2")),
                 file = file.path("fits", paste0("fit_", ORIGIN, "_", design_tag())))

# ---- Diagnostics ----------------------------------------------------------
print(summary(fit))
rh <- brms::rhat(fit)
message("Max R-hat: ", round(max(rh, na.rm = TRUE), 3))
# Posterior predictive check per outcome, e.g.:
# brms::pp_check(fit, resp = "yk", type = "ecdf_overlay", ndraws = 50)

# ---- Project 2027 ----------------------------------------------------------
nd <- make_newdata(d, ORIGIN, priors, tr$scaler)
g  <- get_consts(dat$consts, ORIGIN)

# Park: player's most recent implied park factor. Override for players who
# changed teams, e.g. nd$pf_last[nd$name == "Some Player"] <- 1.03
proj <- project_players(fit, nd, g, pf = nd$pf_last,
                        n_sim = rep(600L, nrow(nd)), ndraws = 1000)

out <- proj$summary %>%
  left_join(nd %>% select(fg_id, w_pa), by = "fg_id") %>%
  arrange(desc(wrc_med)) %>%
  mutate(across(c(wrc_med, wrc_lo80, wrc_hi80, starts_with("pred_")), round),
         across(c(woba_med, k_pct, bb_pct, babip_like, iso_like), ~ round(.x, 3)),
         hr_per600 = round(hr_per600, 1))

dir.create("output", showWarnings = FALSE)
write_csv(out, sprintf("output/projections_%d.csv", ORIGIN + 1))

# Dated snapshot to commit: a prospective record made before the season is played
dir.create("snapshots", showWarnings = FALSE)
write_csv(out %>% mutate(design = design_tag(), through_season = ORIGIN,
                         made_on = as.character(Sys.Date())),
          sprintf("snapshots/projections_%d_%s.csv", ORIGIN + 1, design_tag()))
print(head(out %>% select(name, age, wrc_med, wrc_lo80, wrc_hi80,
                          pred_lo80, pred_hi80, k_pct, bb_pct, hr_per600), 30))

# ---- Plot: top 30 projected hitters (min 300 weighted PA of history) ----------
top <- out %>% filter(w_pa >= 300) %>% slice_head(n = 30) %>%
  mutate(name = factor(name, levels = rev(name)))
p <- ggplot(top, aes(y = name)) +
  geom_linerange(aes(xmin = pred_lo80, xmax = pred_hi80), colour = "grey75", linewidth = 3) +
  geom_linerange(aes(xmin = wrc_lo80, xmax = wrc_hi80), colour = "steelblue", linewidth = 1.5) +
  geom_point(aes(x = wrc_med), size = 2) +
  labs(title = sprintf("%d wRC+ projections", ORIGIN + 1),
       subtitle = "Blue: 80% interval for true talent. Grey: 80% interval for a 600-PA season.",
       x = "wRC+", y = NULL) +
  theme_minimal()
ggsave(sprintf("output/top30_%d.png", ORIGIN + 1), p, width = 8, height = 9, dpi = 150)
