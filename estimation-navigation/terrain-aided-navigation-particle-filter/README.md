# Terrain-Aided Navigation with a Particle Filter

## Context

Lab for the Bayesian estimation course (F-SI301, Signal & Systems track, SISY) at ISAE-SUPAERO, 2022.
Done by Santo Mancuso with Vincenzo Cavalieri.

## Objective

An Autonomous Underwater Vehicle (AUV) travels east between southern Sardinia and Italy. It has no satellite positioning. Instead, it measures the sea-floor depth below it (depth gauge plus acoustic altimeter) and compares it with a bathymetric map stored on board.

The forward speed is well controlled, but unknown perturbations make the vehicle drift sideways. The goal is to write a **bootstrap particle filter** (Sequential Importance Resampling, SIR) that estimates the vehicle position from the depth measurements and the map.

## Method

**State:** $x_k = [x_{1,k},\ x_{2,k}]^\top$ is the position in map grid cells, with $x_1$ pointing east and $x_2$ pointing north. One cell is 30 arc-seconds.

**Motion model:** constant speed east plus a random perturbation.

$$x_{k+1} = x_k + \begin{bmatrix}v_0\\0\end{bmatrix} + w_k,\qquad w_k\sim\mathcal N(0,Q_{real}),\quad Q_{real}=\mathrm{diag}(0.1,\ 10).$$

The simulated true trajectory is also smoothed by a first-order low-pass filter.

**Measurement model:** the measured depth is the map depth $Z$ at the vehicle position, read with bilinear interpolation, plus noise.

$$y_k = Z(x_k) + v_k,\qquad v_k\sim\mathcal N(0,R_{real}),\quad R_{real}=10^2\ \mathrm{m}^2.$$

**Bootstrap particle filter** with $N_p$ particles $\{x^{(i)}, q^{(i)}\}$:

1. *Prediction:* draw $x^{(i)}_{k+1} = x^{(i)}_k + [v_0,0]^\top + w^{(i)}$ with $w^{(i)}\sim\mathcal N(0,Q)$.
2. *Weighting:* set $q^{(i)} \leftarrow q^{(i)}\exp\!\big(-\tfrac{1}{2R}\,(y_{k+1}-Z(x^{(i)}_{k+1}))^2\big)$. Particles that leave the map get weight zero. The weights are then normalised.
3. *Resampling:* if the effective sample size $N_{eff} = 1/\sum_i (q^{(i)})^2$ drops below $0.9\,N_p$, the particles are resampled with multinomial resampling and the weights are reset to $1/N_p$.
4. *Estimate:* the estimate is the weighted mean of the particle cloud, $\hat x = \sum_i q^{(i)} x^{(i)}$ (the plain mean right after a resampling, since the weights are then uniform). A 1σ covariance ellipse of the cloud is drawn at each step.

**Tuning used:**

| Parameter | Value |
|---|---|
| Number of particles $N_p$ | 500 |
| Number of time steps | 150 |
| Initial position error | 50 cells east and 40 cells north (all particles start at the same wrong point) |
| Filter process noise | $Q = 10\,Q_{real}$ |
| Filter measurement noise | $R = 10\,R_{real}$ |

The filter noises are inflated on purpose (see [D4](#d4-why-use-larger-noises-in-the-filter-than-the-real-ones)).

## Folder structure

```
terrain-aided-navigation-particle-filter/
├── src/terrain_navigation_particle_filter.m   main script (filter, studies, figures)
├── data/map.asc                               GEBCO bathymetry grid (496 x 700, depth in m)
└── figures/                                   figures shown in this README
```

## How to run

- MATLAB R2021b or later (tested with R2026b).
- No toolbox is required.

Run `src/terrain_navigation_particle_filter.m`. The map is loaded relative to the script location. The main options are in *Section 0* and the tuning parameters in *Section 2* of the script:

| Option (Section 0) | Default | Role |
|---|---|---|
| `resamplingMethod` | `'multinomial'` | `'multinomial'` or `'none'` (no resampling, plain SIS filter) |
| `numSamples` | 500 | number of particles |
| `startPoint` | `[50 200]` | initial true position [east north] in grid cells |
| `initOffset` | `[50; 40]` | initial guess error of the particles |
| `rngSeed` | 1 | seed of the main run (`[]` for a new random draw at each run) |
| `runStudies` | `false` | `true` also runs the discussion studies D1 to D5 (no animation) |
| `studySeed` | 1 | base seed of the studies |
| `SAVE_FIGURES` | `false` | `true` saves the figures as PNG (110 dpi) in `figures/` |

The filter itself is the local function `run_filter`, called once with the animated display for the main run and many times without display by the studies. It also measures the time spent in each stage (prediction, map interpolation, weight update, resampling). The true trajectory and the measurements come from the local function `generate_truth`.

Run time (R2026b, laptop): under a minute for the default run (animated, 2 figures; the filter itself takes about 12 s with the animation) and 200 to 350 s with `runStudies = true` (6 figures). All the numbers below are printed by the script with the default seeds, so they are reproducible.

## Results

### Main run

With the default settings (500 particles, start (50, 200), particles initialised 50 cells east and 40 cells north of the truth with no spread, $R = 10\,R_{real}$, $Q = 10\,Q_{real}$, seed 1), the script prints:

| Quantity | Value |
|---|---|
| Final position error | 13.73 cells |
| Position RMSE, whole run | 29.09 cells |
| Position RMSE, second half | 12.00 cells |
| Resampling steps | 149 of 149 |

![Main run: map, true trajectory and particle cloud at the last step](figures/pf_main_run_map.png)

*Figure 1: depth contours, true trajectory (black), true position and particle cloud with its 1σ ellipse (red) at the last step.*

![Main run: position error](figures/pf_main_run_error.png)

*Figure 2: east, north and total position error of the weighted particle mean.*

The east error goes from 50 cells to about 0 in 80 steps: the particles can only move east by the process noise ($\sqrt{Q_{11}} = 1$ cell per step), so the initial east offset is corrected slowly, by selecting at each resampling the particles whose depth profile fits best. The north error is corrected faster (in 20 steps) but then swings between about -25 and +15 cells, with jumps (for example steps 85 to 100) when the cloud moves to another position that fits the depth profile: the filter process noise in the north direction ($\sqrt{Q_{22}} = 10$ cells per step) spreads the cloud a lot at every step. The ellipse at the end is elongated north-south for the same reason.

## Discussion

Answers to the five discussion questions of the lab statement. Every study runs without display, on the same 20 simulated trajectories (seeds `studySeed + 1` to `studySeed + 20`) and with the same particle noise for every configuration, so that the differences come from the parameter under study. A run is said to "lock on" when its final error is below 10 cells.

### D1: does the standard algorithm (no resampling) work?

**No.** Single run of Figure 3 (seed `studySeed`), then all 20 trajectories:

| Resampling | Final error | RMSE 2nd half | Mean $N_{eff}$ | Final $N_{eff}$ |
|---|---|---|---|---|
| multinomial | 15.13 | 11.18 | 146.9 | 452.3 |
| none (SIS) | 33.80 | 60.19 | 14.4 | 1.0 |

| Resampling (20 trajectories) | Mean final error | Mean RMSE 2nd half | Median RMSE 2nd half | Runs locked on |
|---|---|---|---|---|
| multinomial | 18.56 | 29.37 | 23.20 | 8/20 |
| none (SIS) | 83.99 | 85.68 | 74.19 | 0/20 |

![D1: resampling or not](figures/study_d1_resampling.png)

*Figure 3: position error and effective sample size with and without resampling (same trajectory, same random draws).*

Without resampling (Sequential Importance Sampling), the particles only follow the motion model and the measurements only change their weights. The likelihood is multiplied at every step, so after a few steps all the weight is on one particle: $N_{eff}$ falls to 1 within the first 5 steps and stays there. The estimate then follows a single particle that is never corrected. The short peaks of $N_{eff}$ back to 500 are the safeguard of the code: when all the weights underflow to zero they are reset to uniform, and the estimate jumps (step 40 in Figure 3). With resampling, the particles that agree with the depth measurements are duplicated, the cloud moves towards the high-likelihood region and the error decreases. No SIS run locked on over the 20 trajectories.

### D2: how many particles?

| $N_p$ | Mean RMSE 2nd half | Median RMSE 2nd half | Mean final error | Runs locked on | Time per step (vectorised) |
|---|---|---|---|---|---|
| 30 | 47.39 | 43.10 | 53.43 | 2/20 | 0.97 ms |
| 100 | 38.16 | 31.93 | 34.62 | 7/20 | 1.09 ms |
| 300 | 37.88 | 29.64 | 29.50 | 9/20 | 1.14 ms |
| 1000 | 34.69 | 29.37 | 22.92 | 9/20 | 1.60 ms |
| 3000 | 27.48 | 27.45 | 20.11 | 9/20 | 2.15 ms |
| 10000 | 42.85 | 27.84 | 36.79 | 6/20 | 4.40 ms |

![D2/D3: number of particles](figures/study_d2_d3_particles.png)

*Figure 4: left, RMSE over the second half of the run for each trajectory (grey) with mean and median; middle, run time per filter step; right, time per stage of the filter (solid: original loop, dashed: vectorised).*

Below 100 particles the cloud is too sparse to contain a particle close to the truth when the terrain becomes informative (2/20 runs lock on with 30 particles). From 300 particles on, the median RMSE stays at 27 to 30 cells and the number of locked runs stops growing (9/20): the remaining error comes from the tuning (initial offset with no initial spread, large north process noise) and from the terrain ambiguity, not from the number of particles. The mean RMSE is driven by the few runs that lock on a wrong position (one run above 200 cells with 10000 particles), so it fluctuates more than the median. **A value between 300 and 1000 particles is a good trade-off for this problem; the default of 500 is in this range.** With the vectorised filter the cost is 1 to 1.6 ms per step up to 1000 particles, so there is no reason to go lower.

### D3: which part of the code is the most sensitive to the number of particles?

Time per filter step, per stage [ms]. The original loop is timed on the first 15 steps of one trajectory (it is too slow for a full study); the vectorised filter is averaged over the 20 full runs. The times vary by 20 to 30 % from one run of the script to the next (machine load); the ratios do not.

| $N_p$ | Version | Prediction | Map `interp2` | Weight update | Resampling |
|---|---|---|---|---|---|
| 30 | loop | 0.034 | 27.931 | 0.026 | 0.310 |
| 300 | loop | 0.048 | 285.929 | 0.050 | 0.287 |
| 3000 | loop | 0.274 | 3055.463 | 0.137 | 14.792 |
| 30 | vectorised | 0.025 | 0.872 | 0.020 | 0.038 |
| 300 | vectorised | 0.048 | 0.877 | 0.041 | 0.085 |
| 3000 | vectorised | 0.242 | 1.192 | 0.102 | 0.423 |
| 10000 | vectorised | 0.793 | 1.406 | 0.276 | 1.424 |

- **Weighting, i.e. reading the map depth of every particle with `interp2` in a loop**, is by far the most expensive part: about 1 ms per particle and per step (3055 ms per step for 3000 particles, more than 99 % of the run time). Each call has a large fixed overhead (argument checks, grid set-up). A single vectorised call for all particles costs 0.87 ms for 30 particles and 1.41 ms for 10000: almost only the fixed overhead.
- **Resampling** is the second one. The original search in the cumulative sum is $O(N_p^2)$: 14.8 ms per step for 3000 particles against 0.29 ms for 300 (52 times more for 10 times more particles). The new version sorts the draws and sweeps the cumulative sum once, $O(N_p \log N_p)$: 0.42 ms for 3000 particles.
- Prediction and weight update are simple vector operations, linear in $N_p$ and cheap.
- Not timed here: the animation (`pause` and `set` on $N_p$ points) and the stored particle history `xxu` ($N \times 2 \times N_p$ values) also grow with $N_p$.

Both versions give exactly the same estimate for the same random draws: the largest difference between the loop and vectorised estimates is 0 for every $N_p$ from 30 to 3000.

### D4: why use larger noises in the filter than the real ones?

| $R/R_{real}$ | $Q/Q_{real}$ | Mean final error | Mean RMSE 2nd half | Median RMSE 2nd half | Mean $N_{eff}/N_p$ | Runs locked on |
|---|---|---|---|---|---|---|
| 1 | 1 | 49.48 | 56.52 | 45.84 | 0.338 | 2/20 |
| 10 | 1 | 66.77 | 66.24 | 59.60 | 0.218 | 4/20 |
| 1 | 10 | 31.00 | 47.67 | 49.46 | 0.150 | 8/20 |
| 10 | 10 (default) | 18.56 | 29.37 | 23.20 | 0.232 | 8/20 |

![D4: filter noises](figures/study_d4_filter_noises.png)

*Figure 5: mean position error over the 20 runs with the real and the inflated noises.*

With the real noises the filter almost never recovers from the wrong initial guess (2/20). The reasons:

- **Larger $Q$: exploration and diversity.** The particles all start at the same wrong point. With $Q_{real}$ they move by only $\sqrt{0.1} = 0.32$ cells per step east, so the 50-cell east offset cannot be covered in 150 steps, and after each resampling the cloud is made of copies of a few particles (sample impoverishment). A larger $Q$ lets the cloud explore a wider area and keeps it diverse. It is the most important of the two: $Q = 10\,Q_{real}$ alone gives 8/20 locked runs. The high $N_{eff}/N_p$ with the real noises (0.338) is not a good sign: the particles are nearly identical, so they get nearly the same weight, but they are at the wrong place.
- **Larger $R$: robustness of the weights.** With $R_{real}$ (10 m standard deviation) and slopes of tens of metres per cell, the likelihood is very peaked: a particle one cell away gets a negligible weight, so the weights degenerate at once when the cloud is not exactly on the truth. A larger $R$ flattens the likelihood, keeps several hypotheses alive, and absorbs the model errors that a real system has (map errors and bilinear interpolation of a coarse map, the true trajectory being low-pass filtered while the filter model is not). Here $R$ alone does not help (4/20, larger RMSE), because without a larger $Q$ the cloud cannot reach the truth anyway; combined with the larger $Q$ it gives the best result (mean RMSE 29.37 instead of 47.67, median 23.20).

### D5: why are some starting points better than others?

Three starts, chosen from the mean depth-gradient norm $|\nabla Z|$ of the map along the band crossed by the vehicle (no land in the area the particles can reach): the default start (one of the roughest areas of the map, near the coast), the flattest area of the map (abyssal plain) and a rough area further north-east. Each start is run with the default prior (50/40-cell offset) and with a known start (no offset), to separate the two phases of the problem: finding the vehicle (acquisition) and following it (tracking).

| Start | $\lvert\nabla Z\rvert$ along the track [m/cell] | Prior | Mean final error | Mean RMSE 2nd half | Median RMSE 2nd half | Runs locked on |
|---|---|---|---|---|---|---|
| default (50, 200) | 65.8 | offset (50, 40) | 18.56 | 29.37 | 23.20 | 8/20 |
| flat (160, 320) | 24.6 | offset (50, 40) | 11.25 | 18.67 | 12.89 | 11/20 |
| rough (200, 380) | 54.9 | offset (50, 40) | 23.76 | 30.16 | 28.62 | 7/20 |
| default (50, 200) | 65.8 | known start | 20.48 | 22.03 | 18.71 | 10/20 |
| flat (160, 320) | 24.6 | known start | 13.75 | 22.41 | 14.34 | 12/20 |
| rough (200, 380) | 54.9 | known start | 8.66 | 9.02 | 7.92 | 11/20 |

![D5: starting points](figures/study_d5_start_points.png)

*Figure 6: true trajectories of the three starts (first run) and mean position error over the 20 runs, with the default prior and with a known start.*

A depth measurement only tells that the vehicle is on one iso-depth line. The position becomes observable when the depth profile along the track is unique, so the information depends on the terrain:

- **Tracking (known start):** the rough area (200, 380) gives by far the best accuracy (mean RMSE 9.02 cells, median 7.92), because each depth sample changes a lot when the position changes by one cell, so the weights discriminate the particles well. On the flat sea floor the depth hardly changes, the weights carry little information and the cloud drifts with the process noise (mean RMSE 22.41). This is the expected effect: the information brought by a measurement grows with the slope.
- **Acquisition (offset of 50/40 cells, no initial spread):** the ranking changes. The flat area gives the lowest error (median 12.89) and the two rough areas the largest (23.20 and 28.62). On rough terrain the likelihood is very multimodal at the scale of the offset: many positions along the path of the cloud match the measured depth profile for a few steps, so the cloud often locks on a wrong mode and the true position is never sampled. The flat area has a smooth, large-scale depth trend, which guides the cloud towards the truth without creating false matches.
- **Ambiguous terrain:** the default track runs near the coast, where the depth contours are elongated roughly east-west, parallel to the track (Figure 1). Even from a known start it locks on only 10 times out of 20 (mean RMSE 22.03): a parallel ridge a few cells north gives almost the same depth profile, and the large north process noise of the filter ($\sqrt{Q_{22}} = 10$ cells per step) lets particles jump to it.

So a good starting point is one where the vehicle first crosses terrain that is informative but not ambiguous, and where the prior covers the true position; rough, distinctive terrain then gives the best accuracy.

## Code clean-up and fixes

The script was cleaned up for publication. The filter structure and the tuning values are the ones from the lab. Bugs fixed:

- **Prediction step:** the speed $v_0$ was added to both coordinates (`xu + v0`) instead of only to the east coordinate. It is now `xu + [v0; 0]`. The process noise now uses the `Q` parameter instead of a hard-coded `10*Qreal`.
- **Time indexing:** the particles predicted to step $k+1$ were weighted with the measurement $y_k$. They are now weighted with $y_{k+1}$ and compared with the true position $x_{k+1}$.
- **Covariance ellipse:** the principal axes were rotated with `V'` instead of `V`.
- **Robustness:** if every weight becomes zero, the weights are reset instead of producing NaN.
- **Estimate:** the estimate is the weighted particle mean instead of the plain mean. Both are equal after a resampling step (uniform weights); the weighted mean is needed for the run without resampling, where the plain mean ignores the measurements.

Additions:

- **Speed:** the depth of all particles is read with one vectorised `interp2` call, and the multinomial resampling sorts the uniform draws and sweeps the cumulative sum once. Both keep the same random draws and the same result; the original versions are kept (`pf.vectorised = false`) and compared in D3.
- **Studies D1 to D5** with 20 trajectories each, fixed seeds, stage timers in the filter, and the optional `SAVE_FIGURES` export.
- **Reproducibility:** the main run uses a fixed seed by default.
- **General:** the map path is relative to the script; the per-step `Neff` print was removed; the `text` variable, which shadowed the built-in function, was renamed; legends were added to the map and error figures; all comments are in English.

## Scope

Covered:

- Bootstrap particle filter with multinomial resampling, animated main run and error plot.
- The five discussion questions of the lab, each answered with a reproducible study and a figure.
- Vectorised weighting and $O(N_p \log N_p)$ resampling, checked against the original versions.

Not covered:

- Other resampling schemes (systematic, stratified, residual), regularised or auxiliary particle filters.
- Map errors: the measurements are simulated from the same map as the one used by the filter, so the filter is never tested against a different or degraded map.
- A joint tuning of the initial spread `initVar`, $Q$ and $R$: the studies keep the lab values (no initial spread, $10\,Q_{real}$, $10\,R_{real}$) and change one factor at a time.
- Real sensor characteristics (altimeter beam footprint, tide, sound speed).

## Files provided by the course

- `data/map.asc`: bathymetry extract from the GEBCO 30 arc-second grid (<http://www.gebco.net/data_and_products/gridded_bathymetry_data/>).
- The script skeleton: map loading and display, trajectory and measurement generation, and the plotting handles. We wrote the prediction, the weighting, the resampling (`resampleMultinomial`) and the tuning.
