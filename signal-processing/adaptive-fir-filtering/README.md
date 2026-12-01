# Adaptive FIR Filtering for Active Noise Cancellation

## Context

- **School:** ISAE-SUPAERO, Modelling course
- **Lab:** *Filtrage adaptatif : étude d'un système anti-bruit* (Adaptive filtering: study of an anti-noise system). Lab statement by Ph. Mouyon (ONERA).
- **Year:** 2022-2023
- **Authors:** Santo Mancuso and Vincenzo Cavalieri

## Objective

The system studied is a duct that carries narrow-band acoustic noise. A digital FIR filter $G$ generates an anti-noise signal $u$ from a microphone measurement of the source. The goal of $u$ is to cancel the noise transmitted at the duct outlet. The lab covers:

1. The fixed FIR filter $G^*_0$, the best FIR approximation of $-F$ (optimal without measurement noise).
2. On-line adaptation of $G$ with the **NLMS** and **LMS** stochastic-gradient algorithms, for stationary and non-stationary sources.
3. On-line adaptation with **RLS** (recursive least squares with forgetting factor $\lambda$).
4. The effect of the measurement noises, of the sampling period and of the adaptation parameters on rejection.

## Method

**System model.**

| Element | Model |
|---|---|
| Noise source | $s = H\,b$, with $b$ normalised white noise and $H(p) = \dfrac{\omega_1^2}{p^2 + 2\xi_1\omega_1 p + \omega_1^2}$, $\xi_1 = 0.01$ |
| Source frequency | stationary: $\omega_1 = 1$ rad/s; non-stationary (default): $\omega_1$ swept linearly from 1 to 5 rad/s over the 125 s horizon |
| Acoustic duct | $y = F\,s$, with $F(p) = \dfrac{g\,\omega_2^2}{p^2 + 2\xi_2\omega_2 p + \omega_2^2}$, $\omega_2 = 3$ rad/s, $\xi_2 = 0.3$, $g = 0.9$ |
| Residual noise | $e = y + u$, with anti-noise $u = G\,s_m$ |
| Measurements (period $\Delta t$) | $s_m = s + b_s$, $e_m = e + b_e$, $b_s$ and $b_e$ white with standard deviations $\sigma_{b_s}$, $\sigma_{b_e}$ |

**Performance index.** $\rho = \sigma_e^2/\sigma_y^2$, printed in dB over the whole horizon and over the last 20% of the horizon (initial transient excluded). The learning curves use a 10 s sliding window.

**Fixed filter $G^*_0$** (`syn_fir_adapte.m`): $g_k = -f(k\Delta t)\,\Delta t$, $k = 0,\dots,N-1$, with $N = \lceil T_{\text{settle}}/\Delta t\rceil$ where $T_{\text{settle}}$ is the horizon chosen by `impulse` for $F$.

**FIR filter in the model.** The regressor $\boldsymbol\varphi_k = [s_{m,k-1},\dots,s_{m,k-N}]^\top$ is a delay line (one-sample delay: the current sample is not used), $u_k = \boldsymbol\varphi_k^\top\boldsymbol\theta_k$, and $u$ is held between samples (zero-order hold).

**Adaptation algorithms** (MATLAB Function block `Adapt_rif` in `Simu_FIR.slx`), all driven by the a priori error $e_{m,k}$:

| Algorithm | Update | Parameters |
|---|---|---|
| NLMS (`NumAlgo = 1`) | $\boldsymbol\theta_{k+1} = \boldsymbol\theta_k - \mu\,\dfrac{e_{m,k}\,\boldsymbol\varphi_k}{\boldsymbol\varphi_k^\top\boldsymbol\varphi_k + \varepsilon}$ | $0<\mu<2$, $\varepsilon = 10$ (`filtre.eps`) |
| LMS (`NumAlgo = 2`) | $\boldsymbol\theta_{k+1} = \boldsymbol\theta_k - \mu\,e_{m,k}\,\boldsymbol\varphi_k$ | $0<\mu<2/\lambda_{\max}(\mathbf R_\varphi)$ |
| RLS (`NumAlgo = 3`) | $\mathbf K_k = \dfrac{\mathbf P_k\boldsymbol\varphi_k}{\lambda + \boldsymbol\varphi_k^\top\mathbf P_k\boldsymbol\varphi_k}$, $\boldsymbol\theta_{k+1} = \boldsymbol\theta_k - \mathbf K_k e_{m,k}$, $\mathbf P_{k+1} = \dfrac{\mathbf P_k - \mathbf K_k\boldsymbol\varphi_k^\top\mathbf P_k}{\lambda}$ | $\lambda$ (`filtre.lambda`), $\mathbf P_0 = P_0\,\mathbf I_N$ with $P_0 = 1$ (`filtre.P0`) |

**Simulation settings.** Solver step $\Delta t_0 = 1/(20 f_c) = 0.0628$ s with $f_c = 5/(2\pi)$ Hz; filter period $\Delta t = $ `dt_factor` $\cdot\,\Delta t_0$; horizon 125 s; $N = 103$ taps at $\Delta t_0$. The source standard deviation printed by the runs is $\sigma_s = 8.19$ for the non-stationary source and $\sigma_s = 3.41$ for the stationary one; the sweeps of `specif_simu.m` use `sig_s = 8.2` (non-stationary studies).

### Changes made to the model and the framework

- **Measurement noise scaling (fixed).** The Band-Limited White Noise blocks `b_s` and `b_e` had "Noise power" $= \sigma^2$ with sample time $\Delta t$, so their standard deviation was $\sigma/\sqrt{\Delta t}$ (about $4\sigma$). The noise power is now $\sigma^2\Delta t$, so `sigma_bs` and `sigma_be` are the actual standard deviations. Check run (same seed, target $\sigma_{b_s} = 4.1$, $\sigma_{b_e} = 2$): measured std$(b_s)$ = 4.094 / 4.005 / 3.970 and std$(b_e)$ = 2.013 / 2.058 / 2.035 for `dt_factor` = 1 / 2 / 4, so the levels no longer depend on $\Delta t$. The three noise blocks use independent seeds (source $b$: 23341, $b_s$: 34567, $b_e$: 45678).
- **RLS implemented.** `Adapt_rif` has a new input `P_k` and output `P_kp1` ($N\times N$), closed by a new Delay block `Delay_P` (initial condition `filtre.P0*eye(filtre.Nx)`, sample time `filtre.dt`). $\mathbf P$ is symmetrised at each step.
- **NLMS regularisation.** The normalisation $\boldsymbol\varphi^\top\boldsymbol\varphi + 10^{-7}$ is now $\boldsymbol\varphi^\top\boldsymbol\varphi + \varepsilon$ with $\varepsilon = 10$ (about 0.1% of $N\sigma_s^2$). With $10^{-7}$ the first samples, where $\boldsymbol\varphi \approx 0$, produce huge updates when $b_e \neq 0$ (study 24 below).
- **Fast Restart.** The swept quantities are passed to the model through two small tunable structures, `adapt` ($\mu$, $\lambda$) and `mesure` ($\sigma_{b_s}$, $\sigma_{b_e}$), so each sweep is compiled once. The whole set of 24 studies (about 400 simulations) runs in about 400 s.
- **Framework.** `eval_perf` returns the performance of each case; `ana_sim` adds $\rho$ over the last 20% and the learning curve; `plot_compare` overlays the runs of a multi-run study; `plot_rho` marks diverged cases; `syn_fir_adapte` plots $-G^*_0$ against $F$ (same scale) and prints the frequency-domain approximation error; the Simulink cache goes to `tempdir` (no `slprj/` or `*.slxc` in the repository).

### Studies (`specif_simu.m`)

| `cas` | Question | Study |
|---|---|---|
| 1 | | Single run: NLMS, $\mu = 0.2$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$ |
| 2 | 3.2a | NLMS ($\mu = 0.1$), sweep of $\sigma_{b_s} \in [0, 2\sigma_s]$, $\sigma_{b_e} = 0$ |
| 3 | 3.3b | NLMS, sweep of $\mu \in [0.01, 1.95]$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$, non-stationary source |
| 4 | 3.2d | NLMS ($\mu = 0.1$), sweep of $\sigma_{b_e} \in [0, \sigma_s]$, $\sigma_{b_s} = 0.6$ |
| 5 | 2.2 | Fixed $G^*_0$, no noise |
| 6 | 2.3 | Fixed $G^*_0$, sweep of $\sigma_{b_s} \in [0, 2\sigma_s]$ |
| 7 | 2.3 | Same as 6 for `dt_factor` = 1, 2, 4 |
| 8 | 3.1b | NLMS from zero, $\mu = 0.1$, no noise |
| 9 | 3.2b | NLMS, sweep of $\mu$, $\sigma_{b_e} = 0$, $\sigma_{b_s} \in \{0, \sigma_s/2, \sigma_s\}$ |
| 10 | 3.2d | NLMS, sweep of $\sigma_{b_e} \in [0, \sigma_s]$, $(\mu, \sigma_{b_s}) \in \{0.05, 0.5\}\times\{0, \sigma_s/2\}$ |
| 11 | 3.3 | NLMS, sweep of $\mu$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$, stationary vs non-stationary |
| 12 | LMS | LMS from zero, $\mu = 1.44\cdot10^{-5}$ (equivalent to NLMS 0.1), no noise |
| 13 | LMS | LMS, sweep of $\mu$ up to the equivalent of NLMS 1.95, $\sigma_{b_s} = \sigma_{b_e} = 0.6$ |
| 14 | 3.2c | NLMS ($\mu = 0.1$), sweep of $\sigma_{b_s} \in [0, \sigma_s]$ for `dt_factor` = 1, 2, 4 |
| 15 | 4.1 | RLS ($\lambda = 0.99$), stationary source, no noise |
| 16 | 4.1 | Learning curves NLMS / LMS / RLS, stationary source, no noise |
| 17 | 4.1 | RLS, sweep of $\lambda \in [0.9, 1]$, no noise, stationary vs non-stationary |
| 18 | 4.2 | RLS, sweep of $\lambda$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$, stationary vs non-stationary |
| 19 | 4.2 | $G^*_0$, NLMS, RLS: sweep of $\sigma_{b_s} \in [0, 2\sigma_s]$ |
| 20 | 4.2 | NLMS, RLS: sweep of $\sigma_{b_e} \in [0, \sigma_s]$, $\sigma_{b_s} = 0$ |
| 21 | 4.2 | Learning curves NLMS / RLS, non-stationary source, $\sigma_{b_s} = \sigma_{b_e} = 0.6$ |
| 22 | 4.1 | RLS, $P_0 \in \{100, 1, 0.01\}$, no noise |
| 23 | 4.2 | RLS, $P_0 \in \{100, 1, 0.01\}$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$ |
| 24 | 3.2d | NLMS, sweep of $\sigma_{b_e}$ for $\varepsilon \in \{10^{-7}, 1, 10\}$ |

Unless stated otherwise the source is non-stationary, the filter starts from zero and $\Delta t = \Delta t_0$.

## Folder structure

```
adaptive-fir-filtering/
├── README.md
├── src/                      % configuration written/modified by the students
│   ├── job.m                 % main script (entry point, RUN_ALL / SAVE_FIGURES flags)
│   ├── init_modele.m         % simulation, noise source and duct parameters
│   ├── init_filtre.m         % adaptation algorithm, G*_0, initial filter, RLS/NLMS settings
│   └── specif_simu.m         % studies 1-24
├── models/
│   └── Simu_FIR.slx          % Simulink model (source, duct, FIR filter, NLMS/LMS/RLS), R2021b format
├── figures/                  % key figures shown below (PNG, 110 dpi)
└── lib/                      % course-provided code (comments translated to English)
    ├── syn_fir_adapte.m      % synthesis of G*_0 and comparison with F
    ├── eval_perf.m           % loop over cases: choix_simu -> sim -> lire_logs -> ana_sim -> plots
    ├── choix_simu.m          % builds "simu", "filtre", "mesure" and "adapt" for case k
    ├── lire_logs.m           % converts Simulink logsout into a structure
    ├── ana_sim.m             % rho, rho over the last 20%, learning curve, coefficient norm
    ├── plot_sim.m            % time histories of a single run
    ├── plot_rho.m            % rho versus the swept parameter
    ├── plot_compare.m        % overlay of the runs of a multi-run study (added)
    ├── save_figures.m        % PNG export of the open figures (added)
    └── add_text.m, merge_text.m, mktit.m, subplot_text.m,
        figure_position.m     % text/figure helpers
```

## How to run

MATLAB R2021b or later with **Simulink** (MATLAB Function blocks, Band-Limited White Noise blocks) and the **Control System Toolbox** (`ss`, `impulse`, `step`, `bodeplot`).

```matlab
cd adaptive-fir-filtering
run('src/job.m')                                        % study "cas" set in job.m (default 3)
RUN_ALL = true; SAVE_FIGURES = true; run('src/job.m')   % all 24 studies, PNGs written to figures/
CAS_LIST = [5 8 15]; run('src/job.m')                   % a chosen list of studies
```

The model reads `simu`, `filtre`, `mesure`, `adapt`, `source` and `canal` from the base workspace, so `job.m` must be run as a script. With `RUN_ALL = true` the full set took 399.5 s on the test machine (MATLAB R2026b), of which about 65 s is the first compilation of the model. The figures below were produced with `RUN_ALL = true; SAVE_FIGURES = true` (the script writes them as `studyNN_k.png`; they were renamed here for readability); the comparison of $F$ and $G^*_0$ is drawn once per sampling period, so it belongs to study 1 in that sequence.

## Results and answers

All numbers below are printed by `job.m` (format: $\rho$ over the whole horizon / over the last 20% of the horizon, in dB).

### 2.1 Synthesis of $G^*_0$

- **Link with $-F$.** $G^*_0$ is the sampled impulse response of $-F$ multiplied by $\Delta t$ (rectangle rule for the convolution $y = f * s$): $g_k = -f(k\Delta t)\Delta t$. Its frequency response is therefore close to $-F(j\omega)$ (Bode plot of $-G^*_0$ and $F$ below).
- **Number of points.** $N = \lceil T/\Delta t\rceil$ where $T$ is the duration chosen by `impulse` to capture the settling of $F$ (here $N\Delta t = 6.47$ s). The FIR must cover the whole impulse response of $F$ ($\xi_2\omega_2 = 0.9$ s$^{-1}$, so the response has decayed after a few seconds); a shorter filter truncates it, a longer one only adds near-zero taps and cost. This gives $N = 103$ at $\Delta t_0$, 52 at $2\Delta t_0$ and 26 at $4\Delta t_0$.
- **Influence of $\Delta t$.** `syn_fir_adapte` prints the relative residual $|F + G|/|F|$ (dB) of $G^*_0$ as implemented in the model:

| $\Delta t$ | Effect included | 1 rad/s | 2 | 3 | 4 | 5 rad/s |
|---|---|---|---|---|---|---|
| 0.0628 s | taps only | -46.1 | -48.7 | -55.9 | -56.7 | -45.8 |
| | + one-sample delay | -24.1 | -18.1 | -14.5 | -12.0 | -10.1 |
| | + zero-order hold | **-20.5** | **-14.5** | **-11.0** | **-8.5** | **-6.6** |
| 0.1257 s | taps only | -37.7 | -40.6 | -45.6 | -39.2 | -32.7 |
| | all effects | -14.5 | -8.5 | -5.0 | -2.6 | -0.7 |
| 0.2513 s | taps only | -26.8 | -29.4 | -31.3 | -25.5 | -19.7 |
| | all effects | -8.5 | -2.6 | 0.7 | 2.9 | 4.4 |

The discretisation and truncation of the impulse response alone are accurate (better than -45 dB at $\Delta t_0$, the impulse and step responses superimpose). What limits $G^*_0$ is the delay of the digital implementation: one sample in the regressor plus about $\Delta t/2$ for the hold, i.e. a phase error of about $1.5\,\omega\Delta t$. Increasing $\Delta t$ degrades both, and the delay error grows with frequency.

![F and G*_0](figures/f_and_g0.png)
*Figure 1: Bode diagram, impulse response and step response of $F$ and $-G^*_0$ at $\Delta t_0$ ($N = 103$).*

### 2.2 Performance of $G^*_0$ without noise (study 5)

$\sigma_s = 8.192$, $\sigma_y = 7.157$, $\sigma_e = 1.599$: powers $\sigma_s^2 = 67.1$, $\sigma_y^2 = 51.2$, $\sigma_e^2 = 2.56$, so $\rho = -13.02$ / -10.96 dB. The filter works (the residual is about 4.5 times smaller in amplitude than the transmitted noise) but $e \neq 0$ because $G^*_0$ is applied with a one-sample delay and a zero-order hold (table above): the residual grows with frequency, which is why $\rho$ is worse over the last 20% of the horizon ($\omega_1$ close to 5 rad/s). Truncation and the rectangle rule contribute far less.

![G*_0 time histories](figures/g0_time_histories.png)
*Figure 2: time histories with the fixed filter $G^*_0$, no measurement noise.*

### 2.3 $G^*_0$ with source measurement noise (studies 6, 7, 19)

| $\sigma_{b_s}$ | 0 | 8.2 ($\sigma_s$) | 16.4 ($2\sigma_s$) |
|---|---|---|---|
| $G^*_0$, $\Delta t_0$ | -13.02 | -6.71 | -1.44 |
| NLMS $\mu = 0.1$ | -25.11 | -9.24 | -5.10 |
| NLMS $\mu = 1$ (study 9) | -30.93 | -13.25 | |

- $\rho$ increases monotonically with $\sigma_{b_s}$: $e = (F + G)s + G\,b_s$, and with $G \approx -F$ the second term injects $F b_s$, whose power grows like $\sigma_{b_s}^2$. At $\sigma_{b_s} = 2\sigma_s$ the fixed filter brings only -1.44 dB.
- **$G^*_0$ is not optimal when $\sigma_{b_s}^2 = \sigma_s^2$.** The adaptive filters, which converge towards the Wiener solution of the noisy problem, do better at the same noise level: -9.24 dB (NLMS, $\mu = 0.1$), -13.25 dB (NLMS, $\mu = 1$), -8.27 dB (RLS, $\lambda = 0.999$), against -6.71 dB for $G^*_0$. The Wiener filter $\mathbf g^* = -(\mathbf R_{ss} + \sigma_{b_s}^2\mathbf I)^{-1}\mathbf R_{ss}\mathbf f$ reduces the gain to limit the injected noise.
- **$\sigma_{b_s}^2 \to +\infty$:** $\mathbf g^* \to \mathbf 0$, the optimal filter is $G^*_\infty = 0$ (no anti-noise, $\rho = 0$ dB). The $G^*_0$ curve tends to 0 dB and would exceed it for larger noise.
- **Sampling period (study 7):** at $\sigma_{b_s} = 0$, $\rho = -13.02$ dB at $\Delta t_0$, -0.34 dB at $2\Delta t_0$ and +4.60 dB at $4\Delta t_0$ (worse than no filter). This matches the delay error of 2.1. The noise sensitivity is similar for all $\Delta t$ (the curves are shifted).
- **$\sigma_{b_e} \neq 0$:** no effect on $G^*_0$. $b_e$ only enters $e_m$, which a fixed filter does not use; it only matters for the adaptation.

![G*_0 for several dt](figures/g0_for_several_dt.png)
*Figure 3: $\rho$ of $G^*_0$ versus $\sigma_{b_s}$ for $\Delta t = \Delta t_0, 2\Delta t_0, 4\Delta t_0$.*

### 3.1 NLMS (studies 8, 16)

**(a)** NLMS is coded in `Adapt_rif` (case 1), the filter starts from zero (`Init = 'zero'`) and the algorithm is chosen with `NomAlgo = 'NLMS'` in `init_filtre.m`; the non-stationary source is set in `init_modele.m`.

**(b)** Without noise, NLMS with $\mu = 0.1$ gives $\rho = -25.11$ / -25.00 dB, against -13.02 / -10.96 dB for $G^*_0$: **adaptation improves the rejection by about 12 dB**. The adaptive filter is not limited to $-F$: because the source is narrow-band, it can compensate the 1.5-sample delay by predicting $s$, which $G^*_0$ cannot. The filter does **not** converge to $G^*_0$: at the end $\lVert\boldsymbol\theta\rVert = 0.399$ against $\lVert G^*_0\rVert = 0.357$, with $\lVert\boldsymbol\theta - G^*_0\rVert/\lVert G^*_0\rVert = 0.37$. With a narrow-band input only the frequency response of $G$ near $\omega_1$ is constrained, so many filters give the same residual. With the non-stationary source $\lVert\boldsymbol\theta\rVert^2$ keeps changing as $\omega_1$ moves (Figure 4): the filter tracks the source and does not settle to a stationary filter. With a stationary source (study 16) $\lVert\boldsymbol\theta\rVert$ becomes constant after about 30 s (Figure 11).

![NLMS no noise](figures/nlms_no_noise.png)
*Figure 4: NLMS ($\mu = 0.1$) from zero, no measurement noise, non-stationary source.*

### 3.2 Parametric analysis of NLMS

**(a) $\sigma_{b_s}$ from 0 to $\sigma_s$, $\sigma_{b_e} = 0$ (studies 2, 19).** $\rho$ goes from -25.11 dB to -9.24 dB at $\sigma_{b_s} = \sigma_s$ (and -5.10 dB at $2\sigma_s$). The adaptive filter stays 2.5 to 12 dB better than $G^*_0$ over the whole range (Figure 13): it converges to the Wiener filter of the noisy regressor, while $G^*_0$ is tuned for $\sigma_{b_s} = 0$.

**(b) Influence of $\mu$ (study 9).**

| $\mu$ | 0.01 | 0.05 | 0.1 | 0.2 | 0.4 | 0.7 | 1 | 1.4 | 1.8 | 1.95 |
|---|---|---|---|---|---|---|---|---|---|---|
| $\sigma_{b_s} = 0$ | -10.31 | -20.79 | -25.11 | -28.55 | -30.57 | -30.95 | -30.93 | -30.52 | -28.74 | -27.74 |
| $\sigma_{b_s} = 4.1$ | -6.01 | -12.15 | -13.98 | -15.72 | -17.70 | -19.14 | -19.22 | -17.30 | -12.54 | -9.64 |
| $\sigma_{b_s} = 8.2$ | -3.41 | -7.87 | -9.24 | -10.58 | -11.94 | -12.94 | -13.25 | -12.24 | -8.53 | -5.54 |

A small $\mu$ adapts too slowly for the moving source (-10 dB at $\mu = 0.01$). The optimum is around $\mu = 0.7$ to 1 for all three noise levels; beyond, the gradient noise produced by $b_s$ in the regressor dominates and $\rho$ degrades quickly near the stability limit $\mu = 2$ (-9.64 dB at $\mu = 1.95$ for $\sigma_{b_s} = 4.1$).

![NLMS mu sweep](figures/nlms_mu_sweep.png)
*Figure 5: NLMS, $\rho$ versus $\mu$ for three levels of source measurement noise ($\sigma_{b_e} = 0$).*

**(c) Larger sampling period (study 14).** At $\sigma_{b_s} = 0$: -25.11 dB ($\Delta t_0$), -14.28 dB ($2\Delta t_0$), -4.84 dB ($4\Delta t_0$); at $\sigma_{b_s} = \sigma_s$: -9.24, -5.75 and +0.52 dB. Doubling $\Delta t$ costs about 11 dB without noise. NLMS degrades much less than $G^*_0$ (-0.34 dB at $2\Delta t_0$) because it partly compensates the delay, but $\Delta t$ cannot be increased much: the sampling period must stay small compared with the source period (here $\omega_{1,\max}\Delta t_0 = 0.31$ rad), otherwise the 1.5-sample delay dominates. The gain is a shorter filter ($N = 52$ or 26) and a lower computational cost.

![NLMS dt](figures/nlms_dt.png)
*Figure 6: NLMS ($\mu = 0.1$), $\rho$ versus $\sigma_{b_s}$ for three sampling periods.*

**(d) $\sigma_{b_e}$ from 0 to $\sigma_s$ (studies 4, 10, 24).**

| $\sigma_{b_e}$ | 0 | 0.82 | 1.64 | 4.1 | 8.2 |
|---|---|---|---|---|---|
| $\mu = 0.05$, $\sigma_{b_s} = 0$ | -20.79 | -20.23 | -19.40 | -16.46 | -12.34 |
| $\mu = 0.5$, $\sigma_{b_s} = 0$ | -30.82 | -22.90 | -17.27 | -9.37 | -3.33 |
| $\mu = 0.05$, $\sigma_{b_s} = 4.1$ | -12.15 | -12.17 | -12.14 | -11.82 | -10.67 |
| $\mu = 0.5$, $\sigma_{b_s} = 4.1$ | -18.35 | -17.30 | -14.88 | -8.76 | -3.04 |

$b_e$ is independent of the regressor, so it does not bias the mean solution, but it is injected directly into each update: the excess error grows like $\mu\,\sigma_{b_e}^2$. A large step is best without $b_e$ and worst with a large $b_e$ (the curves cross between $\sigma_{b_e} = 0.82$ and 1.64); a small step is robust to $b_e$ but slow. With $\sigma_{b_s} = 0.6$ and $\mu = 0.1$ (study 4), $\rho$ goes from -23.74 to -10.80 dB.

**Regularisation $\varepsilon$ (study 24).** With the original $\varepsilon = 10^{-7}$, $\mu = 0.05$ and $\sigma_{b_s} = 0$, $\rho$ goes from -21.00 dB to **+11.29 dB** (+16.41 dB over the last 20%) at $\sigma_{b_e} = \sigma_s$; with $\varepsilon = 1$ it reaches -10.78 dB and with $\varepsilon = 10$ -12.34 dB. During the first samples the delay line is almost empty, so $e_m\boldsymbol\varphi/\boldsymbol\varphi^\top\boldsymbol\varphi$ is enormous when $e_m$ contains $b_e$; the coefficients jump to large values in directions that the narrow-band source does not excite, and they spoil the rejection later when $\omega_1$ moves. $\varepsilon = 10$ (0.1% of $N\sigma_s^2$) removes this without changing the noise-free result (-20.79 vs -21.00 dB), so it is now the default.

![NLMS sigma_be](figures/nlms_sigma_be.png)
*Figure 7: NLMS, $\rho$ versus $\sigma_{b_e}$ for two steps and two source noise levels ($\varepsilon = 10$).*

![NLMS eps](figures/nlms_eps.png)
*Figure 8: effect of the NLMS regularisation $\varepsilon$ on the sensitivity to $\sigma_{b_e}$.*

### 3.3 Non-stationary behaviour (studies 3, 11)

**(a)** The source frequency goes from 1 to 5 rad/s over 125 s (`source.wi = 1`, `source.wf = 5` in `init_modele.m`, a Ramp block in the model).

**(b)** With $\sigma_{b_s} = \sigma_{b_e} = 0.6$:

| $\mu$ | 0.01 | 0.05 | 0.1 | 0.2 | 0.4 | 1 | 1.95 |
|---|---|---|---|---|---|---|---|
| Stationary | -14.15 | -21.64 | **-23.02** | -22.45 | -20.06 | -14.50 | -0.07 |
| Non-stationary | -9.85 | -19.81 | -23.60 | **-25.60** | -24.93 | -20.19 | -4.99 |

The trade-off is **tracking versus noise**: a large $\mu$ follows the drift of $\omega_1$ but amplifies the gradient noise from $b_s$ and $b_e$ (misadjustment $\propto \mu/(2-\mu)$), a small $\mu$ filters the noise but lags behind the source and converges slowly. The best step is larger for the moving source ($\mu \approx 0.2$) than for the stationary one ($\mu \approx 0.1$); over the last 20% the stationary source prefers $\mu = 0.1$ (-26.19 dB) and smaller steps lose little once converged.

![NLMS stationary vs non-stationary](figures/nlms_stationary_vs_non_stationary.png)
*Figure 9: NLMS, $\rho$ versus $\mu$ for the stationary and non-stationary sources.*

### LMS versus NLMS (studies 12, 13, 16)

- LMS with $\mu = 1.44\cdot10^{-5}$ ($= 0.1/(N\sigma_s^2)$, the NLMS-equivalent of 0.1 for the average source power) gives -14.04 / -21.80 dB without noise, against -25.11 / -25.00 dB for NLMS: since $\boldsymbol\varphi^\top\boldsymbol\varphi$ varies a lot along the ramp, the effective step of LMS is too small at low frequency (low power) and the convergence is slow.
- LMS sweep with $\sigma_{b_s} = \sigma_{b_e} = 0.6$: best -18.69 dB at $\mu = 5.8\cdot10^{-5}$ (-23.92 dB over the last 20% at $2.9\cdot10^{-5}$), and **divergence for $\mu \geq 1.0\cdot10^{-4}$** ($\rho$ = +356 dB, then infinite). The rule of thumb $2/(N\sigma_s^2) = 2.9\cdot10^{-4}$ computed with the average power is not conservative: the LMS bound $2/\lambda_{\max}$ depends on the instantaneous power, which is largest at the end of the ramp (Figure 2 shows $s$ growing to about 25).
- Stationary source (study 16): LMS ($\mu = 8.4\cdot10^{-5}$) -17.40 / -30.11 dB, NLMS $\mu = 0.1$ -29.00 / -32.71 dB, NLMS $\mu = 1$ -42.99 / -49.09 dB.

NLMS divides the step by the regressor energy, which makes the step dimensionless, the stability range independent of the signal power ($0<\mu<2$) and the adaptation speed constant along the ramp. LMS is cheaper by one inner product but must be tuned for the worst-case power.

![LMS mu sweep](figures/lms_mu_sweep.png)
*Figure 10: LMS, $\rho$ versus $\mu$ (diverged cases marked at +20 dB).*

### 4.1 RLS (studies 15, 16, 17, 22)

RLS is implemented in `Adapt_rif` (case 3) with the $N\times N$ matrix $\mathbf P$ stored in the new Delay block `Delay_P`, initialised at $P_0\mathbf I_{103}$.

**Check, stationary source, no noise (study 15, $\lambda = 0.99$, $P_0 = 1$):** $\rho = -52.22$ dB over the horizon and **-76.58 dB** over the last 20% ($\sigma_e = 0.008$ for $\sigma_y = 3.368$). RLS reaches -50 dB within about 10 s (Figure 11), where NLMS ($\mu = 1$) settles around -45 to -50 dB and LMS around -30 dB. RLS is fast because it whitens the regressor with $\mathbf P \approx \mathbf R_\varphi^{-1}$, so its convergence does not depend on the eigenvalue spread of the narrow-band input. The final filter is far from $G^*_0$ ($\lVert\boldsymbol\theta - G^*_0\rVert/\lVert G^*_0\rVert = 1.11$): RLS exploits the predictability of the narrow-band source to cancel the delay error, which $G^*_0$ cannot.

![RLS check](figures/rls_check.png)
*Figure 11a: RLS ($\lambda = 0.99$, $P_0 = 1$) from zero, stationary source, no measurement noise.*

![learning curves stationary](figures/learning_curves_stationary.png)
*Figure 11: learning curves and coefficient norms of NLMS, LMS and RLS (stationary source, no noise).*

**Influence of $\lambda$ without noise (study 17):**

| $\lambda$ | 0.9 | 0.95 | 0.98 | 0.99 | 0.995 | 0.999 | 1 |
|---|---|---|---|---|---|---|---|
| Stationary | -57.61 / -70.94 | -54.92 / -72.75 | -52.97 / -74.96 | -52.22 / -76.58 | -51.80 / -77.91 | -51.41 / -77.79 | -51.29 / -75.58 |
| Non-stationary | -53.86 / -52.24 | -54.07 / -52.89 | -55.21 / -55.49 | **-55.50 / -57.07** | -55.38 / -57.26 | -54.22 / -53.92 | -53.40 / -51.73 |

$\lambda$ sets the memory $1/(1-\lambda)$ samples. Without noise all values give at least -50 dB. For the moving source there is an optimum around $\lambda = 0.99$ to 0.995 (memory 100 to 200 samples, 6 to 12 s): a shorter memory has fewer data than parameters ($N = 103$), a longer one keeps outdated information.

![RLS lambda no noise](figures/rls_lambda_no_noise.png)
*Figure 11b: RLS, $\rho$ versus $\lambda$ without noise, stationary and non-stationary sources.*

**Initial matrix $P_0$ (study 22, $\lambda = 0.99$):** $P_0 = 100$: -68.08 dB, $P_0 = 1$: -52.22 dB, $P_0 = 0.01$: -35.73 dB over the horizon, all about -76.6 dB over the last 20%. A large $P_0$ means little confidence in $\boldsymbol\theta_0 = 0$ and a faster start.

![RLS P0 no noise](figures/rls_p0_no_noise.png)
*Figure 12: RLS learning curves for $P_0 = 100, 1, 0.01$ (stationary source, no noise).*

### 4.2 Parametric analysis of RLS (studies 18 to 21, 23)

**$\sigma_{b_s}$ sweep, $\sigma_{b_e} = 0$ (study 19):**

| $\sigma_{b_s}$ | 0 | 1.64 | 4.92 | 8.2 | 16.4 |
|---|---|---|---|---|---|
| $G^*_0$ | -13.02 | -12.58 | -9.71 | -6.71 | -1.44 |
| NLMS $\mu = 0.1$ | -25.11 | -19.59 | -12.74 | -9.24 | -5.10 |
| RLS $\lambda = 0.99$ | -55.50 | -19.29 | -10.83 | -7.52 | -3.87 |
| RLS $\lambda = 0.999$ | -54.22 | -20.16 | -11.67 | -8.27 | -4.44 |

Without noise RLS is 30 dB better than NLMS, but this advantage disappears as soon as $b_s$ is present: the attainable performance is then set by the Wiener filter of the noisy regressor, and both algorithms converge towards it. RLS is slightly worse than NLMS ($\mu = 0.1$) at large $\sigma_{b_s}$ because its memory of about 100 to 1000 samples averages less noise. Both beat $G^*_0$ at every noise level.

![sigma_bs sweep all](figures/sigma_bs_sweep_all.png)
*Figure 13: $G^*_0$, NLMS and RLS versus $\sigma_{b_s}$ (non-stationary source).*

**$\sigma_{b_e}$ sweep, $\sigma_{b_s} = 0$ (study 20):**

| $\sigma_{b_e}$ | 0 | 0.82 | 1.64 | 4.1 | 8.2 |
|---|---|---|---|---|---|
| NLMS $\mu = 0.1$ | -25.11 | -23.72 | -21.56 | -16.09 | -10.69 |
| NLMS $\mu = 0.5$ | -30.82 | -22.90 | -17.27 | -9.37 | -3.33 |
| RLS $\lambda = 0.99$ | -55.50 | -19.87 | -13.85 | -5.90 | +0.12 |
| RLS $\lambda = 0.999$ | -54.22 | -25.60 | -19.59 | -11.63 | -5.61 |

RLS with $\lambda = 0.99$ is very sensitive to $b_e$: its misadjustment is about $N(1-\lambda)/2 \approx 0.5$ for $N = 103$, i.e. the estimate is computed from roughly as many samples as parameters. $\lambda = 0.999$ reduces it about tenfold and is the better choice with noise.

![sigma_be sweep](figures/sigma_be_sweep.png)
*Figure 14: NLMS and RLS versus $\sigma_{b_e}$ ($\sigma_{b_s} = 0$).*

**$\lambda$ sweep with noise, stationary vs non-stationary (study 18, $\sigma_{b_s} = \sigma_{b_e} = 0.6$):**

| $\lambda$ | 0.9 | 0.95 | 0.98 | 0.99 | 0.995 | 0.999 | 1 |
|---|---|---|---|---|---|---|---|
| Stationary | -5.60 / -8.47 | -8.51 / -11.29 | -12.27 / -15.06 | -14.72 / -18.07 | -16.40 / -20.79 | -17.77 / -24.73 | **-17.92 / -25.29** |
| Non-stationary | -12.24 / -12.59 | -15.11 / -15.26 | -18.74 / -19.12 | -20.94 / -22.01 | -22.44 / -24.58 | -23.63 / -27.90 | **-23.76 / -28.38** |

With noise the longest memory is best for both sources: the duct $F$ does not change, only the source spectrum does, so a filter learnt over the whole band 1 to 5 rad/s remains valid and averaging over more samples reduces the noise. The non-stationary case even gives the better $\rho$ here because $\sigma_y$ is larger (7.16 against 3.37) for the same noise levels, and the sweep excites the filter over a wider band. Compared with NLMS on the same configuration (study 11: best -23.02 dB stationary, -25.60 dB non-stationary), RLS is better over the last 20% (-25.29 and -28.38 dB) but worse over the whole horizon for the stationary source, because of its noisy initial transient.

![RLS lambda with noise](figures/rls_lambda_with_noise.png)
*Figure 15: RLS, $\rho$ versus $\lambda$ with noise, stationary and non-stationary sources.*

**Tracking with noise (study 21, non-stationary, $\sigma_{b_s} = \sigma_{b_e} = 0.6$):** NLMS $\mu = 0.1$: -23.60 / -24.22 dB; NLMS $\mu = 0.5$: -24.20 / -24.03 dB; RLS $\lambda = 0.99$: -20.94 / -22.01 dB; RLS $\lambda = 0.999$: -23.63 / **-27.90** dB. RLS with a long memory is the best once converged, NLMS is as good over the whole horizon and simpler ($O(N)$ against $O(N^2)$ operations per step).

![tracking with noise](figures/tracking_with_noise.png)
*Figure 16: learning curves of NLMS and RLS, non-stationary source with noise.*

**$P_0$ with noise (study 23, stationary, $\lambda = 0.999$):** $P_0 = 100$: -8.98 / -24.73 dB, $P_0 = 1$: -17.77 / -24.73 dB, $P_0 = 0.01$: -22.02 / -24.96 dB. With noise a large $P_0$ produces a violent initial transient (the coefficient norm reaches about 8 in the first seconds, Figure 17) because the first noisy samples are fitted exactly; a small $P_0$ regularises the start. $P_0 = 1$ is kept as default, a compromise between this case and the noise-free speed (study 22).

![RLS P0 with noise](figures/rls_p0_with_noise.png)
*Figure 17: RLS learning curves for $P_0 = 100, 1, 0.01$ with measurement noise.*

### Summary

| Configuration (non-stationary source) | $G^*_0$ | NLMS | LMS | RLS |
|---|---|---|---|---|
| No noise | -13.02 | -25.11 ($\mu = 0.1$), -30.95 ($\mu = 0.7$) | -14.04 | -55.50 ($\lambda = 0.99$) |
| $\sigma_{b_s} = \sigma_{b_e} = 0.6$ | | -25.60 ($\mu = 0.2$) | -18.69 | -23.76 ($\lambda = 1$) |
| $\sigma_{b_s} = \sigma_s$, $\sigma_{b_e} = 0$ | -6.71 | -13.25 ($\mu = 1$) | | -8.27 ($\lambda = 0.999$) |

$\rho$ in dB over the whole horizon.

## Scope

Covered: every question of the assignment (2.1 to 2.3, 3.1 to 3.3, 4.1 and 4.2) and the LMS/NLMS comparison, with the studies and figures above.

Not covered:

- The Wiener filter $\mathbf g^*$ for $\sigma_{b_s} > 0$ is discussed and approached by the adaptive filters, but not computed in closed form.
- Each case uses a single noise realisation (fixed seeds), so the values carry some statistical scatter (no Monte Carlo averaging).

## Files provided by the course

The course (Ph. Mouyon, ONERA) provided the following files:

- **Simulation framework:** `eval_perf.m`, `choix_simu.m`, `lire_logs.m`, `ana_sim.m`, `plot_sim.m`, `plot_rho.m` and `syn_fir_adapte.m`.
- **Simulink model:** the structure of `Simu_FIR.slx`.
- **Helper functions** in `lib/`: `add_text`, `merge_text`, `mktit`, `subplot_text` and `figure_position`.

These files are in `lib/`. Their comments were translated to English, and compatibility and analysis additions were made (see "Changes made to the model and the framework").

The students set the study configuration in `src/`, the LMS branch of the `Adapt_rif` block, and the RLS branch with the $\mathbf P$ state.
