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
4. *Estimate:* the estimate is the mean of the particle cloud. A 1σ covariance ellipse of the cloud is drawn at each step.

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

Run `src/terrain_navigation_particle_filter.m`. The map is loaded relative to the script location. The tuning parameters are in *Section 2* of the script.

The script produces two figures:

- **Figure 1** is animated. It shows the depth contours, the true trajectory (black line), the current true position (black dot), the particle cloud and its 1σ ellipse (red).
- **Figure 2** shows the east and north errors and the norm of the position error over time. The final position error is printed in the Command Window.

Convergence depends on the starting point. Where the sea floor is flat, the depth carries little position information and the cloud spreads along the iso-depth lines. Where the terrain is rough (slopes, canyons), the cloud quickly shrinks onto the true position. With the default start (a 50/40-cell offset and no initial spread), the filter does not lock on in every run. The outcome depends on the random draw, so run the script several times or add some initial spread (`initVar`) to see both behaviours.

## Code clean-up and fixes

The script was cleaned up for publication. The filter structure and the tuning values are the ones from the lab. The following bugs were fixed:

- **Prediction step:** the speed $v_0$ was added to both coordinates (`xu + v0`) instead of only to the east coordinate. It is now `xu + [v0; 0]`. The process noise now uses the `Q` parameter instead of a hard-coded `10*Qreal`.
- **Time indexing:** the particles predicted to step $k+1$ were weighted with the measurement $y_k$. They are now weighted with $y_{k+1}$ and compared with the true position $x_{k+1}$.
- **Covariance ellipse:** the principal axes were rotated with `V'` instead of `V`.
- **Robustness:** if every weight becomes zero, the weights are reset instead of producing NaN.
- **General:** the map path is now relative to the script; the per-step `Neff` print and the `tic`/`toc` timing were removed; the `text` variable, which shadowed the built-in function, was renamed; a final error plot was added; and all comments are in English.

## Files provided by the course

- `data/map.asc`: bathymetry extract from the GEBCO 30 arc-second grid (<http://www.gebco.net/data_and_products/gridded_bathymetry_data/>).
- The script skeleton: map loading and display, trajectory and measurement generation, and the plotting handles. We wrote the prediction, the weighting, the resampling (`resampleMultinomial`) and the tuning.
