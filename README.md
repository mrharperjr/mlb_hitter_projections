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

## Model design (results of the 5-origin backtest)

The full model is chosen by environment variables (`R/03_model.R`); the Backtest
workflow sets them from its `designs` and `features` inputs. The **defaults are the
winning design, `slope_nopl_bb`**.

| Switch | Default | Meaning |
|---|---|---|
| `USE_OFFSET` | false | free slope on each outcome's own lagged rate (the model learns extra regression). `true` = offset with slope fixed at 1 |
| `PLAYER_RE` | false | no player effect. `true` = correlated player effects |
| `BETA_BINOMIAL` | true | extra player-season variation beyond binomial luck (precision `phi` per outcome) |
| `FEATURES` | all | process-feature groups; see the ablation below |

Design names combine them: `slope_nopl_bb` (default), `off_nopl_bb`, `off_pl_bb`, ...

What the backtest (origins 2021-2025, 1,661 hitter-seasons) showed:

* **Free slope wins.** RMSE 20.6 vs. 21.5 for Marcel, better in all five years; the
  offset designs only tied Marcel. The learned slope supplies the extra regression
  toward the mean that a fixed offset cannot.
* **The player effect adds nothing** and converged worse (R-hat up to 1.07).
* **Beta-binomial fixes calibration.** Binomial intervals covered about 68% of actual
  wRC+ values for a nominal 80%; with `_bb` coverage is near nominal in every year
  except 2023 (see the shift-ban note below).
* **Shift-ban terms.** The hit model has `z_pull:post2023` and `z_gb:post2023`. In the
  2022-origin fit no training row is post-2023, so those terms were unidentified and
  inflated the 2023 intervals. They are now included only when the training data
  contain post-2023 rows.
* **No age-specific survivor bias** was visible in the pooled results (33+ hitters were
  over-projected by about 1 wRC+ point, within noise), so no correction was added.

**Fit diagnostics.** Each job also writes `age_curve_*.csv` (smooth aging effect per
outcome), `phi_*.csv`, `fixef_*.csv` (fixed effects, including the learned slope on
each lagged rate) and `fit_diag_*.csv` (divergences, max R-hat) next to its backtest
file, since fitted models do not leave the runner.

**Component outputs.** Each backtest also scores projections of K%, BB%, HR per 600
and BABIP against the actual values and against a regressed 3-season average baseline
(`output/component_scores_*.csv`: RMSE, bias, correlation, 50/80/95% interval coverage).

### Feature ablation (do the three pillars earn their place?)

`FEATURES` removes process-feature groups while keeping each outcome's own lagged rate,
age, season effect and playing-time term:

| Group | Features |
|---|---|
| `decisions` | O-Swing%, Z-Swing%, Zone% |
| `contact` | O-Contact%, Z-Contact% |
| `damage` | Barrel%, HardHit%, EV, FB%, Pull%, LD%, GB%, IFFB% (and the shift-ban terms) |
| `speed` | sprint speed |

Specs: `all`, `lag` (no process features), one group, groups joined with `+`
(`decisions+contact`), or a leading `-` to drop groups (`-damage`). Run the Backtest
workflow with `features` set to `["lag","decisions","contact","damage","speed","all"]`
(adding one group at a time) and/or `["-decisions","-contact","-damage","-speed","all"]`
(dropping one at a time). Compare the per-design rows in `backtest_scores_overall.csv`
and `component_scores_overall.csv`; the `lag` row is the floor.

## Comparing with ZiPS and Steamer

`compare_projections.R` scores our backtest projections against FanGraphs preseason
projections on the same hitters and seasons (our model only sees data through the
season before the target; the external files are the preseason projections for that
season). Put exported CSVs in `data/projections/` (see its README), then run
`Rscript compare_projections.R`. FanGraphs' historical preseason projections are
members-only, so the files are exported by hand. Output: per-year and pooled
RMSE/MAE/bias/correlation and a player-clustered bootstrap of the paired difference
(`output/projection_comparison_*.csv`).

**Prospective test.** Run the **Project next season** workflow (or `run_projection.R`),
commit `snapshots/projections_2027_*.csv`, and export the public 2027 Steamer and ZiPS
files now. After the 2027 season, score all three with the same script.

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


## Projection-time and prior options (kept in code, off by default)

Tested on origin 2025 (target 2026): neither helped, so the defaults stay and the workflow no longer exposes them.
They still work from the command line / environment (`SEASON_EFFECT`, `SEASON_W`, `FEATURE_PRIOR_SD`).

| Env var | Values | Result at origin 2025 |
|---|---|---|
| `SEASON_EFFECT` | `latest` (default), `new`, `blend` | `latest` RMSE 20.63, bias -0.1; `blend` 21.19, +4.0; `new` 22.62, +8.4 |
| `FEATURE_PRIOR_SD` | `0.5` (default), 0.25, 0.15 | RMSE 20.63 / 20.62 / 20.62; spread slope unchanged (0.65) |

Design tags gain `_senew`, `_seb50`, `_fp25` suffixes. `score_backtest` reports `bias_*` and `slope_*`.
`compare_projections.R` adds `*_adj`, `blend_*` and `systems_only`.

## Minor league data and the rookie model (in progress)

`R/08_milb.R` loads FanGraphs minor-league batting by level (DSL, CPX, A, A+, AA, AAA), one row per
player x season x level, from `data/milb/milb_<season>.csv` (hand export, used first) or the JSON endpoints
behind the page (unverified). Run the "Pull minor league data" workflow: it caches the data and runs
`explore_milb.R`, which reports coverage, how many MLB debutants have a prior-season MiLB record
(linked by MLBAM id), and how MiLB K%, BB%, ISO and BABIP carry into the next MLB season by level.
The rookie model is built after reading that output.
