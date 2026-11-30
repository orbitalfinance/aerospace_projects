# Adaptive FIR Filtering for Active Noise Cancellation

## Context

- **School:** ISAE-SUPAERO, Modelling course
- **Lab:** *Filtrage adaptatif : étude d'un système anti-bruit* (Adaptive filtering: study of an anti-noise system). Lab statement by Ph. Mouyon (ONERA).
- **Year:** 2022-2023
- **Authors:** Santo Mancuso and Vincenzo Cavalieri

## Objective

The system studied is a duct that carries narrow-band acoustic noise. A digital FIR filter $G$ generates an anti-noise signal $u$ from a microphone measurement of the source. The goal of $u$ is to cancel the noise transmitted at the duct outlet. The lab studies three cases:

1. The fixed FIR filter $G^*_0$, which is the best FIR approximation of $-F$. It is optimal when there is no measurement noise.
2. On-line adaptation of $G$ with the **NLMS** and **LMS** stochastic-gradient algorithms, for stationary and non-stationary noise sources.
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

**LMS adaptation.** This is case 2 of the same block. It uses the same sign convention as NLMS, but the step is not normalised:

$$
\boldsymbol\theta_{k+1} = \boldsymbol\theta_k - \mu\,e_{m,k}\,\boldsymbol\varphi_k, \qquad 0 < \mu < \frac{2}{\lambda_{\max}(\mathbf{R}_{\varphi})} \approx \frac{2}{N\,\sigma_{s_m}^2}
$$

**Simulation settings.**

- Sampling period: $\Delta t = 1/(20 f_c)$, with $f_c = 5/(2\pi)$ Hz, the highest source frequency.
- Horizon: 125 s.
- Filter: NLMS, initialised at zero.
- Source: non-stationary, with $\omega_1$ going from 1 to 5 rad/s.
- Default study (`cas = 3`): sweep of $\mu \in [0, 2]$ with $\sigma_{b_s} = \sigma_{b_e} = 0.6$.

The study is selected with `cas` in `job.m`, which calls `specif_simu(cas)`. A study can contain several runs of `eval_perf`. This is needed when a second parameter changes, because `plot_rho` handles one swept parameter only. For each run, the following can be overridden:

- the algorithm (`'sans'`, `'NLMS'` or `'LMS'`);
- the initial filter (`'zero'` or `'G_0*'`);
- the source type (stationary, with $\omega_1 = $ `source.wi`, or the 1 to 5 rad/s ramp);
- the filter sampling period, through `dt_factor`. This is an integer, and `filtre.dt = dt_factor * simu.dt`.

| `cas` | Assignment | Study |
|---|---|---|
| 1 | | Single run: NLMS, $\mu = 0.2$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$ |
| 2 | 3.2a | NLMS, sweep of $\sigma_{b_s} \in [0, 2\sigma_s]$, $\sigma_{b_e} = 0$ |
| 3 | 3.3b | NLMS, sweep of $\mu \in [0, 2]$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$, non-stationary source (default) |
| 4 | 3.2d | NLMS, sweep of $\sigma_{b_e} \in [0, \sigma_s]$, $\sigma_{b_s} = 0.6$ |
| 5 | 2.2 | Fixed $G^*_0$, $\sigma_{b_s} = \sigma_{b_e} = 0$ |
| 6 | 2.3 | Fixed $G^*_0$, sweep of $\sigma_{b_s} \in [0, 2\sigma_s]$, $\sigma_{b_e} = 0$ |
| 7 | 2.3 | Same as case 6, for `dt_factor` = 1, 2 and 4 (3 runs) |
| 8 | 3.1b | NLMS from zero, $\mu = 0.1$, $\sigma_{b_s} = \sigma_{b_e} = 0$ |
| 9 | 3.2b | NLMS, sweep of $\mu$, $\sigma_{b_e} = 0$, for $\sigma_{b_s} \in \{0, \sigma_s/2, \sigma_s\}$ (3 runs) |
| 10 | 3.2d | NLMS, sweep of $\sigma_{b_e} \in [0, \sigma_s]$, for $(\mu, \sigma_{b_s}) \in \{0.05, 0.5\} \times \{0, 0.6\}$ (4 runs) |
| 11 | 3.3 | Same as case 3 with a stationary source, for comparison |
| 12 | | LMS from zero, $\mu = 10^{-4}$, $\sigma_{b_s} = \sigma_{b_e} = 0$ |
| 13 | | LMS, sweep of $\mu \in [0, 10^{-3}]$, $\sigma_{b_s} = \sigma_{b_e} = 0.6$ |
| 14 | 3.2c | NLMS ($\mu = 0.1$), sweep of $\sigma_{b_s} \in [0, \sigma_s]$, $\sigma_{b_e} = 0$, for `dt_factor` = 1, 2 and 4 (3 runs) |

`sigma_s = 3.4` in `specif_simu.m` is the value implied by the original sweep ($0$ to $6.8 \approx 2\sigma_s$). The LMS steps are indicative. Check both against the $\sigma_s$, $\sigma_{s_m}$ and $N_x$ shown in the figure text boxes.

## Folder structure

```
adaptive-fir-filtering/
├── README.md
├── src/                      % configuration written/modified by the students
│   ├── job.m                 % main script (entry point)
│   ├── init_modele.m         % simulation, noise source and duct parameters
│   ├── init_filtre.m         % adaptation algorithm, initial impulse response
│   └── specif_simu.m         % studies 1-14 (sweeps of sigma_bs, mu, sigma_be, dt; G*_0, NLMS, LMS)
├── models/
│   └── Simu_FIR.slx          % Simulink model (source, duct, FIR filter, NLMS/LMS adaptation)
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
- the default algorithm, initialisation and `dt_factor` in `init_filtre.m`;
- the default source frequency sweep in `init_modele.m`;
- the studies themselves in `specif_simu.m`. A non-empty `algo`, `init`, `stationary` or `dt_factor` field overrides the defaults above.

Simulink writes cache files to the current folder: `slprj/` and `Simu_FIR.slxc`. Do not commit them.

## Known limitations of the provided model

- **RLS is not implemented** in the `Adapt_rif` block. `'sans'`, `'NLMS'` and `'LMS'` are implemented. If `'RLS'` is selected, `init_filtre` issues a warning and the filter is left unchanged. The per-time-step console messages of the original block have been removed.
- **Measurement noise scaling.** $b_s$ and $b_e$ come from Band-Limited White Noise blocks with "Noise power" $= \sigma^2$ and sample time `filtre.dt`. Their actual standard deviation is therefore $\sigma/\sqrt{\Delta t}$ and not $\sigma$, which is about $4\sigma$ at the default $\Delta t \approx 0.063$ s. This also means that changing `dt_factor` changes the real noise level. Use the $\sigma_{s_m}$ printed by `ana_sim` to get the real noise-to-source ratio.
- **Independent noise seeds (fixed).** In the original model the three Band-Limited White Noise blocks ($b$, $b_s$, $b_e$) shared the same seed (23341) and sample time, so $b_s$ and $b_e$ were scaled copies of the source excitation $b$. The measurement noises now use their own seeds (`Mesure de s`: 34567, `Mesure de e`: 45678); the source keeps 23341. Each run still uses the same (reproducible) realisations, so $\rho$ values may differ slightly from those obtained with the original model.

## Discussion

These answers to the "why" and "comment" questions of the assignment come from theory only. The numerical values must come from running `job.m`.

**2.2: why $e \neq 0$ with $G^*_0$ and no noise.** $G^*_0$ is only an approximation of $-F$, for three reasons:

- $g_k = -f(k\Delta t)\Delta t$ is a rectangle-rule discretisation of the convolution integral.
- The impulse response is truncated to $N$ samples, so its tail is lost.
- The FIR filter runs at $\Delta t$ and holds $u$ between samples, which adds a delay of about $\Delta t/2$.

So $e = (F + G^*_0)\,s \neq 0$. The error decreases when $\Delta t$ decreases and $N\Delta t$ grows, at the cost of a longer filter, because $N \propto 1/\Delta t$.

**2.3: why $G^*_0$ is not optimal when $\sigma_{b_s}^2 = \sigma_s^2$.** With measurement noise, $u = G(s + b_s)$ and

$$
e = (F + G)\,s + G\,b_s
$$

$G^*_0 \approx -F$ cancels the first term but filters $b_s$ through $-F$. When $\sigma_{b_s}^2 = \sigma_s^2$, the injected term $F b_s$ can be as large as $y$ itself. The optimal FIR filter (Wiener) minimises $E\{e^2\}$. With $\mathbf{R}_{ss}$ the covariance matrix of the regressor built from $s$ and $\mathbf{f}$ the sampled response of $F$:

$$
\mathbf{g}^* = -(\mathbf{R}_{ss} + \sigma_{b_s}^2\mathbf{I})^{-1}\mathbf{R}_{ss}\,\mathbf{f}
$$

This filter shrinks the gain where $b_s$ dominates, so it differs from $\mathbf{g}^*_0 = -\mathbf{f}$ as soon as $\sigma_{b_s} > 0$. When $\sigma_{b_s}^2 \to +\infty$, $\mathbf{g}^* \to \mathbf{0}$: the best filter is $G^*_\infty = 0$. This means no anti-noise at all, and $\rho = 1$.

**2.3: influence of $\sigma_{b_e}$ on $G^*_0$.** There is none. $b_e$ only enters $e_m$, which is used by the adaptation and not by a fixed filter.

**3.1b: convergence of NLMS.** Without measurement noise, the NLMS update drives $\boldsymbol\theta$ towards a filter that cancels $e$ at the frequencies present in $s$. Because the source is narrow-band, $\mathbf{R}_{ss}$ is ill-conditioned: only the frequency response of $G$ around $\omega_1$ is constrained, so the filter need not converge to $G^*_0$. With the 1 to 5 rad/s ramp, the target keeps moving and $\boldsymbol\theta$ does not converge to a stationary filter: it tracks the source.

**3.2: effect of the measurement noises on the adaptation.**

- $b_s$ enters the regressor. The adaptive filter therefore converges to the Wiener solution above, not to $-F$, and it can outperform the fixed $G^*_0$ when $\sigma_{b_s} > 0$.
- $b_e$ is zero-mean and independent of $\boldsymbol\varphi$. It does not bias the mean solution, but it adds gradient noise, so the misadjustment grows roughly as $\mu\,\sigma_{b_e}^2$.
- Increasing $\Delta t$ shortens the filter and reduces the cost. It is limited by the discretisation and delay error of $G$, and by the Nyquist limit $\omega_{1,\max}\Delta t < \pi$.

**NLMS vs LMS.** The LMS step multiplies a gradient estimate whose size scales with $\lVert\boldsymbol\varphi\rVert^2 \approx N\sigma_{s_m}^2$, so:

- the LMS stability bound $\mu < 2/\lambda_{\max} \approx 2/(N\sigma_{s_m}^2)$ depends on the signal power and on $N$;
- the effective adaptation speed changes when the source power changes, which happens along the frequency ramp.

NLMS divides the step by $\boldsymbol\varphi^\top\boldsymbol\varphi + \varepsilon$, which gives a dimensionless step and the power-independent stability range $0 < \mu < 2$. Here $\varepsilon$ avoids a division by zero. A given NLMS step $\mu_N$ corresponds to an LMS step of about $\mu_N/(N\sigma_{s_m}^2)$.

**3.3: choice of $\mu$, tracking vs noise.**

- A large $\mu$ adapts fast and tracks the drift of $\omega_1$ with a small lag error. It also amplifies the gradient noise due to $b_s$ and $b_e$: the misadjustment grows with $\mu/(2-\mu)$ for NLMS.
- A small $\mu$ filters the noise but lags behind the source.

The best $\mu$ balances the two errors. It is larger for the non-stationary source (case 3) than for the stationary one (case 11).

## Scope

Covered:

- 2.1: synthesis of $G^*_0$ and comparison with $F$, through `syn_fir_adapte`. The influence of $\Delta t$ is studied with `dt_factor`.
- 2.2: case 5.
- 2.3: cases 6 and 7, plus the theoretical answers above.
- 3.1: NLMS in the model, and case 8.
- 3.2a to 3.2d: cases 2, 9, 14 and 10, with case 4 as a single-configuration version of 3.2d.
- 3.3: stationary and non-stationary source, cases 3 and 11.
- LMS in the model, cases 12 and 13.

Not covered:

- **RLS (section 4)** is not implemented. It needs a new $N \times N$ state $P$ in the Simulink model, with its initial value and forgetting factor $\lambda$.
- **No results are stored.** All figures and values of $\rho$ must be produced by running `job.m` in MATLAB/Simulink. The LMS steps and `sigma_s` in `specif_simu.m` may need tuning after a first run.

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
- the main script;
- the LMS branch of the `Adapt_rif` block (the course left it as "not coded").
