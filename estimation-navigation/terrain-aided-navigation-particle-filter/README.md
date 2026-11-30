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

The filter noises are inflated on purpose. A larger $Q$ keeps the particle cloud diverse, so it can still find the true trajectory after starting from a wrong point. A larger $R$ makes the likelihood flatter, which avoids early weight degeneracy and absorbs the interpolation errors of the coarse map.

## Folder structure

```
terrain-aided-navigation-particle-filter/
├── src/terrain_navigation_particle_filter.m   main script
└── data/map.asc                               GEBCO bathymetry grid (496 x 700, depth in m)
```

## How to run

- MATLAB R2021b or later (it should also run on versions from R2016b, which added local functions in scripts).
- No toolbox is required.

Run `src/terrain_navigation_particle_filter.m`. The map is loaded relative to the script location. The main options are in *Section 0* and the tuning parameters in *Section 2* of the script:

| Option (Section 0) | Default | Role |
|---|---|---|
| `resamplingMethod` | `'multinomial'` | `'multinomial'` or `'none'` (no resampling, plain SIS filter) |
| `numSamples` | 500 | number of particles |
| `startPoint` | `[50 200]` | initial true position [east north] in grid cells |
| `initOffset` | `[50; 40]` | initial guess error of the particles |
| `rngSeed` | `[]` | `[]` for a new random draw at each run, an integer for a reproducible run |
| `runStudies` | `false` | `true` also runs the discussion studies D1, D2/D3 and D5 (no animation, takes longer) |
| `studySeed` | 1 | base seed of the studies |

The filter itself is the local function `run_filter`, called once with the animated display for the main run, and many times without display by the studies. The true trajectory and the measurements come from the local function `generate_truth`.

The script produces two figures:

- **Figure 1** is animated. It shows the depth contours, the true trajectory (black line), the current true position (black dot), the particle cloud and its 1σ ellipse (red).
- **Figure 2** shows the east and north errors and the norm of the position error over time. The final position error, the position RMSE, the number of resampling steps and the run time are printed in the Command Window.

With `runStudies = true`, three more figures and tables in the Command Window are produced (see [Discussion](#discussion)):

- **Figure 3 (D1):** position error and effective sample size $N_{eff}$, with and without resampling, on the same trajectory with the same random draws.
- **Figure 4 (D2/D3):** position RMSE over the second half of the run and run time for $N_p$ = 100, 300, 1000 and 3000 particles (5 trajectories per value). The run time is measured for the vectorised filter and for the original per-particle loop; the table also prints the largest difference between the two estimates, which should be zero.
- **Figure 5 (D5):** true trajectories and mean position error over time for three starting points.

Convergence depends on the starting point. Where the sea floor is flat, the depth carries little position information and the cloud spreads along the iso-depth lines. Where the terrain is rough (slopes, canyons), the cloud quickly shrinks onto the true position. With the default start (a 50/40-cell offset and no initial spread), the filter does not lock on in every run. The outcome depends on the random draw, so run the script several times or add some initial spread (`initVar`) to see both behaviours.

## Code clean-up and fixes

The script was cleaned up for publication. The filter structure and the tuning values are the ones from the lab. The following bugs were fixed:

- **Prediction step:** the speed $v_0$ was added to both coordinates (`xu + v0`) instead of only to the east coordinate. It is now `xu + [v0; 0]`. The process noise now uses the `Q` parameter instead of a hard-coded `10*Qreal`.
- **Time indexing:** the particles predicted to step $k+1$ were weighted with the measurement $y_k$. They are now weighted with $y_{k+1}$ and compared with the true position $x_{k+1}$.
- **Covariance ellipse:** the principal axes were rotated with `V'` instead of `V`.
- **Robustness:** if every weight becomes zero, the weights are reset instead of producing NaN.
- **Estimate:** the estimate is the weighted particle mean instead of the plain mean. Both are equal after a resampling step (uniform weights), which is almost every step with the default threshold; the weighted mean is needed for the run without resampling, where the plain mean ignores the measurements.
- **Speed:** the depth of all particles is read with one vectorised `interp2` call, and the multinomial resampling sorts the uniform draws and sweeps the cumulative sum once ($O(N_p \log N_p)$ instead of $O(N_p^2)$). Both changes keep the same random draws and the same result; the original versions are kept (`pf.vectorised = false`) and compared in study D3.
- **General:** the map path is now relative to the script; the per-step `Neff` print and the `tic`/`toc` timing were removed; the `text` variable, which shadowed the built-in function, was renamed; a final error plot was added; and all comments are in English.

## Discussion

Answers to the discussion questions of the lab statement. They are based on the theory and on the code; the numbers for this repository are produced by the studies (`runStudies = true`) and are not quoted here.

### D1: does the standard algorithm (no resampling) work?

No, not on this problem. Without resampling (Sequential Importance Sampling) the particles keep moving with the motion model only, and the measurements only change their weights. The weights are multiplied at every step by a likelihood that is very peaked compared with the spread of the cloud, so after a few steps almost all the weight is on one or two particles: $N_{eff}$ falls towards 1 (weight degeneracy). From then on the estimate follows one particle that is not corrected any more, and since the cloud started away from the truth (`initOffset`), it may never contain a particle close to the true trajectory. Resampling duplicates the particles that agree with the depth measurements and drops the others, so the cloud moves to the high-likelihood region and the filter can converge. Study D1 shows the error and $N_{eff}$ of both versions on the same trajectory and random draws.

### D2: how many particles?

The cloud must cover the initial uncertainty (here a 50 x 40 cell offset with no initial spread, then a process noise of $Q = 10\,Q_{real}$ per step) with enough density so that some particles are close to the true trajectory when the terrain becomes informative. Too few particles (around 100) give a cloud that can lock on a wrong but similar depth profile and does not recover. Beyond some value the error stops decreasing and only the run time grows. A few hundred to about a thousand particles is the expected trade-off for this map and tuning (the default is 500); study D2 shows the RMSE for 100 to 3000 particles over 5 trajectories to choose the value. The answer depends on the starting point (D5) and on the initial uncertainty: a wider prior needs more particles.

### D3: which part of the code is the most sensitive to the number of particles?

- **Weighting with `interp2` in a loop over the particles:** one `interp2` call per particle and per step. Each call has a large fixed overhead (input checks, grid set-up), so this part is $O(N_p)$ with a big constant. It is now replaced by a single vectorised call for all particles.
- **Resampling search:** the original `resampleMultinomial` searches the cumulative sum linearly for each of the $N_p$ draws, which is $O(N_p^2)$ and becomes the dominant cost for large $N_p$. The new version sorts the draws and sweeps the cumulative sum once, $O(N_p \log N_p)$, with exactly the same indices for the same draws.
- **Display and storage:** the animation (`pause`, `set` on $N_p$ points) and the stored particle history `xxu` ($N \times 2 \times N_p$) also grow with $N_p$. The studies run without display.

Study D3 times both implementations for each $N_p$ and checks that they give the same estimate.

### D4: why use larger noises in the filter than the real ones?

(Already discussed in [Method](#method).) A larger $Q$ keeps the cloud diverse after each resampling and lets it explore a wider area, which compensates the sample impoverishment and the wrong initial guess. A larger $R$ flattens the likelihood, which slows down the weight degeneracy and absorbs the model errors: bilinear interpolation of a coarse map (one cell is about 926 m), map errors, and the true trajectory being low-pass filtered while the filter model is not.

### D5: why are some starting points better than others?

A depth measurement only constrains the position to an iso-depth line. The position becomes observable when the depth profile along the trajectory is unique, i.e. when the sea floor has strong and varied gradients. Over a flat sea floor (abyssal plain, start (150, 300)) many positions give the same depths: the cloud spreads along the iso-depth lines, the weights barely discriminate the particles and the error stays large or converges slowly. Over rough terrain (slopes, sea mounts, start (430, 230)) each depth sample is very informative and the cloud quickly shrinks onto the true position, provided some particles are close enough at the start. Repetitive terrain (parallel ridges) can also create ambiguous, multimodal posteriors. The three starts were chosen from the mean depth-gradient norm of the map along the band crossed by the vehicle; study D5 shows the mean error over time for each of them.

## Scope

Covered:

- Bootstrap particle filter with multinomial resampling, animated main run and error plot.
- Optional studies: resampling or not (D1), number of particles and run time (D2/D3), starting point (D5), all reproducible with fixed seeds.
- Vectorised weighting and $O(N_p \log N_p)$ resampling, with the original versions kept for comparison.
- Written answers to the discussion questions D1 to D5.

Not covered:

- No figure or number from the studies is included: they must be generated in MATLAB with `runStudies = true` (the scripts could not be run for this version).
- Other resampling schemes (systematic, stratified, residual), regularised or auxiliary particle filters, and a full map-error model are not implemented.
- The time-varying or position-dependent quality of the map and the real sensor characteristics (altimeter beam footprint, tide, sound speed) are not modelled.

## Files provided by the course

- `data/map.asc`: bathymetry extract from the GEBCO 30 arc-second grid (<http://www.gebco.net/data_and_products/gridded_bathymetry_data/>).
- The script skeleton: map loading and display, trajectory and measurement generation, and the plotting handles. We wrote the prediction, the weighting, the resampling (`resampleMultinomial`) and the tuning.
