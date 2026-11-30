# Pitch-Attitude Control with a Rate-Saturated Actuator and Anti-Windup

## Context

Graded design project (*Bureau d'Études*) for the course **Commande des systèmes** (control systems) at **ISAE-SUPAERO**, 2022. Written in MATLAB/Simulink by Santo Mancuso.

The plant is the linearised longitudinal (pitch) dynamics of a fast aircraft or missile at an open-loop **unstable** flight point. The elevator is driven by a first-order actuator. The project tunes a PID attitude controller, studies how actuator rate saturation degrades the loop and causes a limit cycle, then designs an **anti-windup** loop that enlarges the stability domain.

## Objective

1. Tune a PID controller so that the pitch attitude $\theta$ has a response time of about 1.5 s with adequate gain and phase margins.
2. Implement it as a 4-gain structure ($k_p, k_i, k_d, k_c$) and choose the feed-forward gain $k_c$ to limit the overshoot.
3. Add a rate-saturated actuator and predict the resulting limit cycle with the first-harmonic (describing-function) method.
4. Add an anti-windup gain $k_{aw}$ and tune it to enlarge the stability domain, so that the loop can still follow a step $\theta_c = 1$.

## Method

**Plant and controller**

$$
\Sigma(s) = \underbrace{\frac{1}{1+0.1s}}_{\text{actuator}}\;\underbrace{\frac{5}{s^2-1}}_{\text{pitch dynamics}},
\qquad
C(s) = 0.8\,\frac{(1+s)^2}{s} = k_d s + k_p + \frac{k_i}{s}
$$

which gives $k_p = 1.6$, $k_i = 0.8$, $k_d = 0.8$. Both $\theta$ and $q=\dot\theta$ are measured. The 4-gain implementation (`sys1.slx`) is equivalent to the unity-feedback loop when $\dot\theta_c = 0$. The feed-forward gain $k_c$ only moves the closed-loop zeros, so it can be used to shape the transient response.

**Saturated actuator.** The actuator is modelled as $\dot\delta_r = \mathrm{sat}_L\big(10(\delta_c-\delta_r)\big)$ with $L = 1$, which limits the deflection **rate**.

**First-harmonic analysis.** `linmod` isolates the linear part $G(s)$ seen by the saturation. A limit cycle of amplitude $x_0$ and frequency $\omega_c$ is predicted where

$$
G(j\omega_c) = -\frac{1}{N(x_0)}, \qquad N(x_0) \approx \frac{4L}{\pi x_0}\ \ (x_0 \gg L),
$$

that is, where the Nyquist plot of $G$ crosses the negative real axis.

**Anti-windup.** The integrator input is corrected by $-k_{aw}\,(u_{\text{sat,in}} - u_{\text{sat,out}})$. The correction is zero while the saturation is inactive, so the nominal linear behaviour is preserved. Changing $k_{aw}$ deforms the Nyquist plot of $G$. The best $k_{aw}$ minimises $N_{\min} = -1/\operatorname{Re}G(j\omega_c)$, which maximises the limit-cycle amplitude $x_0$ and therefore the stability domain.

**Influence of $k_c$ (Q1.4).** With the 4-gain law $\delta_c = k_c\theta_c + \tfrac{k_i}{s}(\theta_c-\theta) - k_p\theta - k_d q$ and $A(s)P(s) = N(s)/D(s) = 50/\big((s+10)(s^2-1)\big)$:

$$
\frac{\theta}{\theta_c} = \frac{N(s)\,(k_c s + k_i)}{s\,D(s) + N(s)\,(k_d s^2 + k_p s + k_i)}
$$

The denominator does not depend on $k_c$, so the poles stay the same. Only the zero $-k_i/k_c$ moves. The script builds this transfer function directly (no Simulink) for $k_c \in \{0, k_p/4, k_p/2, k_p\}$. It prints the poles, zeros, overshoot and settling time, and overlays the step responses.

## Folder structure

```
pitch-control-anti-windup/
├── README.md
├── src/
│   ├── pid_linear_design.m      Q1.1-1.2: margins, closed-loop poles, step response (schema2.slx)
│   └── anti_windup_analysis.m   Main script: PID check, 4-gain PID, kc sweep, describing function, kaw tuning, simulations
├── models/
│   ├── schema2.slx              L(s) = C(s)Sigma(s) in unity feedback (uses tau)
│   ├── WindUP_1.slx             Open-loop actuator + pitch dynamics (reference, not used by scripts)
│   ├── WindUP_2.slx             L(s) in unity feedback, used for linmod
│   ├── sys1.slx                 4-gain PID implementation, linear actuator
│   ├── sys2.slx                 Same, with rate-saturated actuator (time simulation, step 0.8)
│   ├── sys3.slx                 Linear part G(s) seen by the saturation (no anti-windup)
│   ├── sys4.slx                 Saturated loop with anti-windup gain kaw (time simulation, step 1)
│   └── sys5.slx                 Linear part G(s) seen by the saturation, with anti-windup gain kaw
└── figures/
    ├── 1.fig                    Simulink Scope exports of time responses saved by the student
    └── 2.fig                    (open with openfig('figures/1.fig'))
```

The assignment names the anti-windup *analysis* model `sys4` and the *simulation* model `sys5`. In this project the names are **swapped**: `sys5.slx` is the analysis model passed to `linmod`, and `sys4.slx` is the time simulation.

## How to run

- MATLAB **R2021b or later** (the models were last saved with R2022a).
- Toolboxes: **Control System Toolbox** and **Simulink**.

```matlab
run('src/pid_linear_design.m')      % Part 1 (linear design)
run('src/anti_windup_analysis.m')   % Parts 1-3 (saturation and anti-windup)
```

Each script adds `models/` to the path itself and defines all workspace variables the models need (`tau`, `p_A..p_D`, `kp`, `ki`, `kd`, `kc`, `kaw`). Run the scripts as scripts (base workspace), not from inside a function, because Simulink reads these variables from the base workspace. To also run the `sys2`/`sys4` time simulations, set `RUN_SIMULATIONS = true` at the top of `anti_windup_analysis.m`.

## Results and discussion

**PID tuning**
- The PID controller $C(s)$ stabilises the unstable plant with correct margins.
- $C(s)$ differs from the 4-gain scheme: the 4-gain implementation lacks the $\dot\theta_c$ term, so the two are equivalent only for $\dot\theta_c = 0$.
- Changing $k_c$ changes the step response while the closed-loop poles stay the same. With $k_c = 0$ the response is slower.
- With $k_c = k_p/2$ there is no overshoot and the response is still fast. This value is used from then on.

**Saturated actuator**
- The saturation limits the rate of the actuator that drives the elevator deflection.
- For a step $\theta_c = 0.8$ the actuator saturates (`sys2.slx`: saturated actuator output overlaid on the command).
- From the linear part $G(s)$, the first-harmonic method gives the limit-cycle frequency $\omega_c$. The predicted period $2\pi/\omega_c$ matches the period measured on the actuator scope. The script prints $\omega_c$ and $2\pi/\omega_c$.
- The script also prints the equivalent saturation gain $N = -1/\operatorname{Re}G(j\omega_c)$ and the predicted limit-cycle amplitude without anti-windup. It uses the same formula $x_0 = 4L/(\pi N)$ as the $k_{aw}$ study and, as a check, the exact describing function of the saturation. $x_0$ is the amplitude at the saturation input, i.e. the actuator rate demand $10(\delta_c - \delta_r)$.
- With `RUN_SIMULATIONS = true`, `sys2.slx` is simulated for $\theta_c \in \{0.2, 0.5, 0.7, 0.8, 0.9\}$ and the $\theta$ responses are overlaid (Q2.2).

**Anti-windup**
- The Nyquist plots of the linear part seen by the saturation are drawn for negative and positive $k_{aw}$ (Q3.2).
- $k_{aw}$ is varied to make $x_0$ as large as possible, which enlarges the stability domain.
- The optimal anti-windup gain is **$k_{aw} \approx 0.3$**, which gives the largest $x_0$. The script prints the optimum found on the grid $k_{aw} \in [0.2, 0.8]$.
- Larger gains (e.g. $k_{aw} = 2$) give better time-domain performance even though their $x_0$ is smaller. The student's interpretation is that, for a system of order greater than 2, the limit-cycle amplitude alone does not characterise the stability domain: large-amplitude trajectories can still come back towards the origin. The describing-function estimate is therefore only indicative.
- With higher anti-windup gains, larger input steps can be applied.
- A more rigorous analysis of the stability domain would rely on Lyapunov methods.
- With `RUN_SIMULATIONS = true`, `sys4.slx` is simulated for $k_{aw} \in \{0, k_{aw,opt}, 2\}$ and $\theta_c \in \{0.8, 1, 1.2\}$ (Q3.4). $k_{aw} = 0$ reproduces the loop without anti-windup.

**How the simulation loops work.** Both models save their root Outports (`SaveOutput` on, Dataset format). `Out1` is $\theta$ (and `Out2` is $q$ in `sys4`). The script reads them with `simOut = sim(model, 'ReturnWorkspaceOutputs', 'on')`. The actuator signals ($\delta_r$ and the saturated rate) are only wired to Scope blocks, so you must open the scopes to see them. The step amplitude is a literal in each Step block. The script changes it with `set_param` on the loaded model, restores it afterwards and never saves the `.slx` files.

## Scope

**Covered by the scripts**
- Q1.1 to Q1.3: margins, closed-loop poles, step response, 4-gain implementation (`linmod` on `sys1`).
- Q1.4: $k_c$ sweep on the linear closed loop (transfer functions), poles vs zeros, overshoot.
- Q2.2: time simulations of the saturated loop for several step amplitudes (Simulink, optional flag).
- Q2.3 and Q2.4: Nyquist plot of $G(s)$, limit-cycle frequency, period and predicted amplitude.
- Q3.1 to Q3.3: analysis model, Nyquist plots for negative and positive $k_{aw}$, $N(k_{aw})$ and $x_0(k_{aw})$ curves, optimal $k_{aw}$.
- Q3.4: time simulations with and without anti-windup and for several $k_{aw}$ (Simulink, optional flag).

**Not covered**
- The written justifications and comments asked by the assignment (Q2.1, the "comment" items, and the comparison of the predicted and simulated limit cycles in Q2.4) are not written in the repository. The Results section above summarises the student's conclusions.
- All time-domain results need Simulink: set `RUN_SIMULATIONS = true` and run the script in MATLAB. No simulation output is stored in this repository, apart from the two scope exports in `figures/`.
- The actuator rate and deflection are not logged by the models (Scope blocks only), so the scripts do not plot them.
- The limit-cycle amplitude comes from the first-harmonic method, which is an approximation. It is not checked against a measured amplitude.

## Files provided by the course

The assignment statement (J.-M. Biannic and P. Mouyon, ISAE-SUPAERO) is not included. Its block diagrams and the MATLAB snippets of its Section 4 (`linmod`/`nyquist` usage) guided the structure of the scripts. The Simulink models were built by the student.
