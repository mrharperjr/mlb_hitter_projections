# Hierarchical Bayesian Hitter Projections (v1)

Projects next-season **wRC+** for MLB position players with a multivariate
hierarchical model in **brms/Stan**. The model works on the *process* of a plate
appearance, not the final result:

```
lagged, regressed skills  ──►  7 conditional PA-outcome probabilities  ──►  event rates  ──►  wOBA  ──►  wRC+
(swing decisions, contact,       (brms, correlated player effects,          (deterministic, per posterior draw)
 damage, batted-ball, speed)      aging splines, season effects)
```

## Files

| File | Purpose |
|---|---|
| `00_setup.R` | One-time package + CmdStan install |
| `R/utils.R` | Constants, FanGraphs column mapping, count derivation, wOBA/wRC+ math |
| `R/01_get_data.R` | Pulls FanGraphs leaderboards, Savant sprint speed and FG Guts (cached in `data/`) |
| `R/02_features.R` | Empirical-Bayes shrinkage and lagged features |
| `R/03_model.R` | brms formula, priors and fit |
| `R/04_project.R` | Posterior draws → rates → wOBA → wRC+, plus posterior predictive simulation |
| `R/05_backtest.R` | Marcel baseline, rolling-origin backtest and scoring |
| `run_projection.R` | Fits on 2016–2026 and writes 2027 projections + a chart |
| `run_backtest.R` | Fits origins 2021–2025, scores projections for 2022–2026 against Marcel |

Run from the project root: `source("run_backtest.R")` or `source("run_projection.R")`.

## Model

### 1. The PA as a chain of conditional binomials
With n = PA − IBB − SH (the wOBA denominator):

| Step | Outcome | Trials | Main drivers |
|---|---|---|---|
| 1 | HBP | n | player trait |
| 2 | K | n − HBP | O-Swing, Z-Swing, O-Contact, Z-Contact |
| 3 | uBB | remaining | O-Swing, Z-Swing, Zone%, Z-Contact |
| 4 | HR | contact events | Barrel%, HardHit%, EV, FB%, Pull% |
| 5 | Hit (non-HR) | balls in play | HardHit%, LD%, GB%, IFFB%, sprint speed, Pull × shift ban |
| 6 | XBH | non-HR hits | HardHit%, Barrel%, LD%, Pull%, sprint speed |
| 7 | 3B | XBH | sprint speed |

Chaining binomials is equivalent to a multinomial over {HBP, K, BB, HR, 1B, 2B, 3B, out}.
It also lets each outcome have its own predictors and its own amount of shrinkage.

### 2. Features: regressed, lagged skills
For target season *t*, each stat is a weighted rate over *t−1, t−2, t−3*
(weights 1.0 / 0.8 / 0.6), regressed toward the league mean:

rate = (Σ wⱼ·numⱼ + k·m) / (Σ wⱼ·denⱼ + k)

The prior strength **k** is estimated from the data for each stat (beta-binomial
method of moments). As a result, K% regresses very little while BABIP regresses a lot.
No future data enters the features.

### 3. Hierarchical structure (per outcome, logit link)
```
y ~ s(age) + z_lpa + z_features + (1 | p | player) + (1 | season)
```
* `s(age)`: a separate aging curve for each outcome (power, contact and speed age differently).
* `(1 | p | player)`: residual player skill. The shared `p` ID gives a **correlated
  multivariate random effect** across outcomes, so it learns the covariance of latent skills.
* `(1 | season)`: run environment, ball changes and rule changes. Projections use
  the most recent season's effect (a random-walk assumption).
* `z_lpa`: log of weighted past PA. Playing time carries the team's own information about talent.

### 4. To wRC+
For each posterior draw, the conditional probabilities are combined into event rates.
These are converted to wOBA with that season's FanGraphs linear weights, and then
to wRC+ with the FanGraphs formula. The park factor is **backed out** from each
player's observed wOBA and wRC+. This handles traded players and absorbs small
differences in league constants.

Two kinds of uncertainty are reported:
* **Talent interval:** the posterior of the expected rate.
* **Predictive interval:** talent plus binomial luck over a season of N PA, simulated draw by draw.
  This is the interval to check for calibration.

## Backtest
For each origin T, the model is fit only on data through T. It then projects T+1
for hitters with at least 200 PA in T+1, compared with a Marcel-style baseline
(5/4/3 weights, 1,200 PA of regression, Marcel age adjustment). Outputs:

* PA-weighted RMSE / MAE and correlation (model vs. Marcel)
* Coverage of the 50 / 80 / 95% predictive intervals
* CRPS (proper scoring rule for the full distribution)
* `output/calibration.png`

## Running in the cloud for free (GitHub)

**Batch backtest on GitHub Actions.** Standard runners are free and unlimited
on *public* repos (4 CPUs, 16 GB RAM, 6-hour limit per job).
1. Push this folder to a **public** GitHub repo.
2. Open the repo's **Actions** tab, choose **Backtest**, then **Run workflow**.
   You can edit the origin list and iterations there.
3. The workflow pulls the data once, then fits every origin **in parallel**, one
   4-CPU job each (`run_one_origin.R`). Finally it scores them together (`combine_backtest.R`).
4. Download the **backtest-results** artifact from the run page. It contains the
   CSVs and `calibration.png`.

If FanGraphs blocks requests from GitHub's servers and the data job fails, run
`load_all_data()` on your laptop and commit the `data/` folder. The workflow reuses
committed files instead of downloading them. If a fit gets close to the 6-hour
limit, lower `iter` (for example to 1000).

**Interactive work in Codespaces.** On the repo page, choose **Code**, then
**Codespaces**, then **Create codespace**. The devcontainer installs R, brms and
CmdStan, and serves RStudio on port 8787. Personal accounts get 120 free hours a
month; a 4-core machine uses that up faster than a 2-core one. Stop the codespace
when you're done.

**Locally**, a single origin runs with `Rscript run_one_origin.R 2025`.

## Quick test case (debug GitHub first)

`test_walk_rate.R` projects 2026 walk rate from 2021–2025 data and compares last
year's rate, a regressed weighted average, and a small brms model. Run it
locally with `Rscript test_walk_rate.R` (set `RUN_STAN=false` to skip brms), or
on GitHub via **Actions → Test walk rate → Run workflow**. Untick `run_stan` to
test only the R install and FanGraphs pull (a few minutes). The run uploads the
FanGraphs `data/` files as an artifact, which you can commit to the repo if
FanGraphs blocks GitHub's servers.

## Model design switches

Two environment variables choose the full model's design (`R/03_model.R`); the
Backtest workflow sets them from its `designs` input.

| Design | `USE_OFFSET` | `PLAYER_RE` | Meaning |
|---|---|---|---|
| `off_nopl` (default) | true | false | lagged rate as an offset, no player effect |
| `off_pl` | true | true | offset + correlated player effects |
| `slope_nopl` | false | false | free slope on the lagged rate, no player effect |
| `slope_pl` | false | true | the original v1 design |

Append **`_bb`** to any name (for example `off_nopl_bb`, the workflow default) for a
**beta-binomial** likelihood (`BETA_BINOMIAL=true`). It adds a precision parameter
`phi` per outcome, i.e. player-season variation beyond binomial luck. Predictive
seasons are simulated by drawing each conditional probability from
`Beta(mu*phi, (1-mu)*phi)` and then binomial luck. In the first full backtest the
plain-binomial design covered only 68% of actual wRC+ values with its nominal 80%
intervals (and its talent interval was about 3 wRC+ points wide), so `_bb` is the
default. Check the `phi_*` rows in the fit summary: very large values mean little
extra variation, very small ones mean the prior is doing the work.

**Fit diagnostics.** Each job also writes `age_curve_*.csv` (smooth aging effect
per outcome), `phi_*.csv` (beta-binomial precision) and `fit_diag_*.csv`
(divergences, max R-hat) next to its backtest file, since fitted models do not
leave the runner.

**Component outputs.** Each backtest also scores projections of K%, BB%, HR per 600
and BABIP against actual 2nd-season values and against a regressed 3-season
average baseline (`output/component_scores_*.csv`: RMSE, bias, correlation, and
50/80/95% predictive interval coverage).

Why: in `test_walk_rate.R` a player effect on top of lagged rates did worse than
without it (it re-learns the same past outcomes), and the offset design was
slightly better than the free slope. Predictive intervals from all binomial
variants were too narrow (63-71% coverage for a nominal 80%); the test now also
tries a beta-binomial likelihood (which fixed coverage there; it is now available
in the full model as the `_bb` suffix).

**Recommended order:** run the Backtest workflow with its defaults (one origin,
one design, 800 iterations) to debug, then the full origin list, ideally with two
designs (for example `["off_nopl", "slope_pl"]`) to compare them.

## Practical notes
* **Untested run:** this code was written without access to an R session.
  Expect a few first-run fixes, mostly FanGraphs column names (`pick_col()` will
  print the available names if one is missing) or brms prior syntax.
* **Runtime:** each fit has about 6k player-seasons, 7 outcomes and a 6-dimensional
  correlated random effect. Expect roughly 30–90 minutes per fit on a laptop with
  4 chains. While iterating, use one origin with `chains = 2, iter = 1000`.
  `fits/` caches the models; delete a file there to refit.
* **Rookies** (no prior MLB season) are excluded from v1 because they have no lagged
  features. MiLB translation is planned for v2.
* **Park:** projections use the player's last implied park factor. Override it for
  players who changed teams this offseason.
* The binomial likelihood assumes talent is constant within a season. If backtest
  coverage comes out a bit low, that's the likely reason; a beta-binomial or
  observation-level effect is the fix.

## Roadmap (v2+)
1. **Raw Stan latent-skill model:** replace the lagged features with latent skills
   that follow an AR(1) process across seasons. Treat observed rates as noisy
   measurements (a measurement-error model). The model then learns its own recency weights.
2. **MiLB translation:** level-specific translation factors with partial pooling, to cover rookies.
3. **Bat tracking (2023+):** bat speed, squared-up rate, swing length.
4. **Platoon splits:** shrunk toward handedness-specific league splits.
5. **Playing-time model:** project PA as well, to produce counting stats and WAR.
6. **Archetype priors:** a mixture over hitter types for the population distribution.
