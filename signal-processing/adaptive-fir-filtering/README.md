# Adaptive FIR Filtering for Active Noise Cancellation

## Context

- **School:** ISAE-SUPAERO, Modelling course
- **Lab:** *Filtrage adaptatif : étude d'un système anti-bruit* (Adaptive filtering: study of an anti-noise system). Lab statement by Ph. Mouyon (ONERA).
- **Year:** 2022-2023
- **Authors:** Santo Mancuso and Vincenzo Cavalieri

## Objective

The system studied is a duct that carries narrow-band acoustic noise. A digital FIR filter $G$ generates an anti-noise signal $u$ from a microphone measurement of the source. The goal of $u$ is to cancel the noise transmitted at the duct outlet. The lab studies three cases:

1. The fixed FIR filter $G^*_0$, which is the best FIR approximation of $-F$. It is optimal when there is no measurement noise.
2. On-line adaptation of $G$ with the **NLMS** stochastic-gradient algorithm, for stationary and non-stationary noise sources.
3. The effect of the measurement noises and of the adaptation step on rejection performance.

## Method

**System model.** The block diagram has five elements:

| Element | Model |
|---|---|
| Noise source | $s = H\,b$, with $b$ normalised white noise and $H(p) = \dfrac{\omega_1^2}{p^2 + 2\xi_1\omega_1 p + \omega_1^2}$ |
| Source parameters | $\xi_1 = 0.01$; $\omega_1$ is swept linearly from `source.wi` to `source.wf` over the horizon |
| Acoustic duct | $y = F\,s$, with $F(p) = \dfrac{g\,\omega_2^2}{p^2 + 2\xi_2\omega_2 p + \omega_2^2}$ |
| Duct parameters | $\omega_2 = 3$ rad/s, $\xi_2 = 0.3$, $g = 0.9$ |
| Residual noise | $e = y + u$, with anti-noise $u = G\,s_m$ |

The signals measured at sampling period $\Delta t$ are:

- the source, $s_m = s + b_s$;
- the residual noise, $e_m = e + b_e$.

$b_s$ and $b_e$ are white noises with standard deviations $\sigma_{b_s}$ and $\sigma_{b_e}$.

**Performance index.** Rejection is measured by the ratio of residual to transmitted noise power:

$$
\rho = \frac{\sigma_e^2}{\sigma_y^2}
$$

**Fixed filter $G^*_0$.** This filter is computed in `syn_fir_adapte.m`. When $\sigma_{b_s}=0$ the ideal filter is $-F$. $G^*_0$ is its sampled and truncated impulse response:

$$
g_k = -f(k\Delta t)\,\Delta t, \qquad k = 0,\dots,N-1, \qquad N = \lceil T_{\text{settle}}(F)/\Delta t\rceil
$$

**NLMS adaptation.** This is the `Adapt_rif` block in `Simu_FIR.slx`. The regressor $\boldsymbol\varphi_k$ holds the last $N$ samples of $s_m$, and the anti-noise is $u_k = \boldsymbol\varphi_k^\top \boldsymbol\theta_k$. The coefficients follow the normalised gradient of $e_m^2$:

$$
\boldsymbol\theta_{k+1} = \boldsymbol\theta_k - \mu\,\frac{e_{m,k}\,\boldsymbol\varphi_k}{\boldsymbol\varphi_k^\top\boldsymbol\varphi_k + \varepsilon}, \qquad 0 < \mu < 2
$$

**Simulation settings.**

- Sampling period: $\Delta t = 1/(20 f_c)$, with $f_c = 5/(2\pi)$ Hz, the highest source frequency.
- Horizon: 125 s.
- Filter: NLMS, initialised at zero.
- Source: non-stationary, with $\omega_1$ going from 1 to 5 rad/s.
- Default study (`specif_simu(3)`): sweep of $\mu \in [0, 2]$ with $\sigma_{b_s} = \sigma_{b_e} = 0.6$.

Other cases are selected with the argument of `specif_simu`:

| Case | Study |
|---|---|
| 1 | Single run |
| 2 | Sweep of $\sigma_{b_s}$ |
| 3 | Sweep of $\mu$ (default) |
| 4 | Sweep of $\sigma_{b_e}$ |

## Folder structure

```
adaptive-fir-filtering/
├── README.md
├── src/                      % configuration written/modified by the students
│   ├── job.m                 % main script (entry point)
│   ├── init_modele.m         % simulation, noise source and duct parameters
│   ├── init_filtre.m         % adaptation algorithm, initial impulse response
│   └── specif_simu.m         % parametric studies (sweeps of sigma_bs, mu, sigma_be)
├── models/
│   └── Simu_FIR.slx          % Simulink model (source, duct, FIR filter, NLMS adaptation)
└── lib/                      % course-provided code (comments translated to English)
    ├── syn_fir_adapte.m      % synthesis of G*_0 and comparison with F (Bode, impulse, step)
    ├── eval_perf.m           % loop over cases: choix_simu -> sim -> lire_logs -> ana_sim -> plots
    ├── choix_simu.m          % builds the "simu" and "filtre" structures for case k
    ├── lire_logs.m           % converts Simulink logsout into a structure
    ├── ana_sim.m             % computes rho and the coefficient norm
    ├── plot_sim.m            % time histories of a single run
    ├── plot_rho.m            % rho versus the swept parameter
    └── add_text.m, merge_text.m, mktit.m, subplot_text.m,
        figure_position.m                    % text/figure helpers
```

## How to run

You need MATLAB R2021b or later with these products:

- **Simulink**, to run `Simu_FIR.slx`. The model uses MATLAB Function blocks and Band-Limited White Noise blocks.
- **Control System Toolbox**, for `ss`, `impulse`, `step` and `bode` in `syn_fir_adapte.m`.

To run the study, type in MATLAB:

```matlab
cd adaptive-fir-filtering
run('src/job.m')
```

`job.m` adds `src/`, `lib/` and `models/` to the path. It then runs the full chain:

1. `init_modele`
2. `init_filtre`, which calls `syn_fir_adapte`
3. `specif_simu`
4. `eval_perf`, which runs `sim('Simu_FIR')` for each case

The Simulink model reads `simu`, `filtre`, `source` and `canal` from the base workspace. For this reason, `job.m` must be run as a script and not wrapped in a function.

To change the study, edit:

- the case number in `job.m` (`specif_simu(cas)`);
- the algorithm and initialisation in `init_filtre.m` (`'sans'` or `'NLMS'`, and `'zero'` or `'G_0*'`);
- the source frequency sweep in `init_modele.m` (set `source.wf = source.wi` for a stationary source).

Simulink writes cache files to the current folder: `slprj/` and `Simu_FIR.slxc`. Do not commit them.

## Known limitations of the provided model

- **Only `'sans'` and `'NLMS'` are implemented** in the `Adapt_rif` block. Selecting `'LMS'` or `'RLS'` leaves the filter unchanged, and a message is printed at every time step.
- **The NLMS branch also prints `NLMS` at every time step**, so the console output is very long.
- **Independent noise seeds (fixed).** In the original model the three Band-Limited White Noise blocks ($b$, $b_s$, $b_e$) shared the same seed (23341) and sample time, so $b_s$ and $b_e$ were scaled copies of the source excitation $b$. The measurement noises now use their own seeds (`Mesure de s`: 34567, `Mesure de e`: 45678); the source keeps 23341. Each run still uses the same (reproducible) realisations, so $\rho$ values may differ slightly from those obtained with the original model.

## Results

No figures or numerical results are stored in this repository. Running `job.m` produces the following:

- a comparison of $F$ and $G^*_0$ (Bode diagram, impulse and step responses);
- for each case, a printed line with $\rho$ in dB;
- for a sweep, $\rho$ versus the swept parameter and the evolution of $\lVert\boldsymbol\theta\rVert$ over time.

## Files provided by the course

The course (Ph. Mouyon, ONERA) provided the following files:

- **Simulation framework:** `eval_perf.m`, `choix_simu.m`, `lire_logs.m`, `ana_sim.m`, `plot_sim.m`, `plot_rho.m` and `syn_fir_adapte.m`.
- **Simulink model:** the structure of `Simu_FIR.slx`.
- **Helper functions** in `lib/`: `add_text`, `merge_text`, `mktit`, `subplot_text` and `figure_position`.

These files are in `lib/`. Their comments were translated to English, and a few compatibility fixes were made. For example, the obsolete `dbode`, `dimpulse` and `dstep` calls were replaced, and `sim` now returns its logs explicitly.

The students set the study configuration in `src/`:

- the algorithm choice and its numeric code for Simulink;
- the zero initialisation;
- the non-stationary source sweep;
- the parametric sweeps of $\sigma_{b_s}$, $\mu$ and $\sigma_{b_e}$;
- the main script.
