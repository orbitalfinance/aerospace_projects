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

which gives $k_p = 1.6$, $k_i = 0.8$, $k_d = 0.8$. Both $\theta$ and $q=\dot\theta$ are measured. The 4-gain implementation (`sys1.slx`) is $\delta_c = k_c\theta_c + \tfrac{k_i}{s}(\theta_c-\theta) - k_p\theta - k_d q$.

**Influence of $k_c$.** With $A(s)P(s) = N(s)/D(s) = 50/\big((s+10)(s^2-1)\big)$:

$$
\frac{\theta}{\theta_c} = \frac{N(s)\,(k_c s + k_i)}{s\,D(s) + N(s)\,(k_d s^2 + k_p s + k_i)}
$$

The denominator does not depend on $k_c$, so the poles stay the same. Only the zero $-k_i/k_c$ moves.

**Saturated actuator.** The actuator is modelled as $\dot\delta_r = \mathrm{sat}_L\big(10(\delta_c-\delta_r)\big)$ with $L = 1$.

**First-harmonic analysis.** `linmod` on `sys3.slx` gives the linear part $G(s)$ seen by the saturation (input: saturation output, output: saturation input, sign changed). A limit cycle of amplitude $x_0$ (at the saturation input) and frequency $\omega_c$ is predicted where

$$
G(j\omega_c) = -\frac{1}{N(x_0)}, \qquad
N(x) = \frac{2}{\pi}\left(\arcsin\frac{L}{x} + \frac{L}{x}\sqrt{1-\frac{L^2}{x^2}}\right) \approx \frac{4L}{\pi x}\ \ (x \gg L),
$$

that is, where the Nyquist plot of $G$ crosses the negative real axis. The script locates the crossing by interpolating the sign change of $\operatorname{Im}G$.

**Anti-windup.** The integrator input is corrected by $-k_{aw}\,(u_{\text{sat,in}} - u_{\text{sat,out}})$ (`sys4.slx`). The correction is zero while the saturation is inactive, so the nominal linear behaviour is preserved. Changing $k_{aw}$ deforms the Nyquist plot of the linear part seen by the saturation (`sys5.slx`). The best $k_{aw}$ minimises $N_{\min} = -1/\operatorname{Re}G(j\omega_c)$, which maximises the predicted limit-cycle amplitude $x_0$.

**Time simulations.** `sys2.slx` (no anti-windup, step at $t = 1$ s) and `sys4.slx` (anti-windup, step at $t = 0$) are simulated over 40 s with `Simulink.SimulationInput` objects that set the step amplitude and $k_{aw}$, so the `.slx` files are not modified by the scripts. A run is classified as *converges* when $|\theta-\theta_c| < 1\%$ and the saturation is inactive over the last 5 s, and as *diverges* when $|\theta|$ grows beyond $10\,\theta_c + 10$. The **critical step amplitude** $\theta_c^*$ (largest step that still converges) is found by bisection. Just below $\theta_c^*$ the trajectory follows the unstable limit cycle for several periods before it converges. Comparing it with the trajectory just above $\theta_c^*$ (which diverges) gives the time at which the two split. The period and the amplitude of the saturation input are measured on the complete periods before that time.

## Folder structure

```
pitch-control-anti-windup/
├── README.md
├── src/
│   ├── pid_linear_design.m      Q1.1-1.2: margins, closed-loop poles, step response (schema2.slx)
│   └── anti_windup_analysis.m   Q1.1-3.4: 4-gain PID, kc sweep, describing function, kaw tuning, simulations
├── models/
│   ├── schema2.slx              L(s) = C(s)Sigma(s) in unity feedback (uses tau)
│   ├── WindUP_1.slx             Open-loop actuator + pitch dynamics (reference, not used by scripts)
│   ├── WindUP_2.slx             L(s) in unity feedback, used for linmod
│   ├── sys1.slx                 4-gain PID implementation, linear actuator
│   ├── sys2.slx                 Same, with rate-saturated actuator (time simulation)
│   ├── sys3.slx                 Linear part G(s) seen by the saturation (no anti-windup)
│   ├── sys4.slx                 Saturated loop with anti-windup gain kaw (time simulation)
│   └── sys5.slx                 Linear part G(s) seen by the saturation, with anti-windup gain kaw
└── figures/                     PNG figures written by the scripts (SAVE_FIGURES = true)
```

The assignment names the anti-windup *analysis* model `sys4` and the *simulation* model `sys5`. In this project the names are **swapped**: `sys5.slx` is the analysis model passed to `linmod`, and `sys4.slx` is the time simulation.

`sys2.slx` and `sys4.slx` log their root Outports (Dataset format): `sys2` gives $\theta$, the saturation input $10(\delta_c-\delta_r)$, the saturation output $\dot\delta_r$ and $\delta_r$. `sys4` gives $\theta$, $q$ and the same three actuator signals.

## How to run

- MATLAB **R2021b or later**, with **Simulink** and the **Control System Toolbox**.

```matlab
run('src/pid_linear_design.m')      % Part 1 (linear design), about 1 min
run('src/anti_windup_analysis.m')   % Parts 1-3 (saturation and anti-windup), 2 to 4 min
```

Each script adds `models/` to the path itself and defines all workspace variables the models need (`tau`, `p_A..p_D`, `kp`, `ki`, `kd`, `kc`, `kaw`). Run the scripts as scripts (base workspace), not from inside a function, because Simulink reads these variables from the base workspace. In `anti_windup_analysis.m`, `RUN_SIMULATIONS = false` skips the Simulink time simulations of Section 5. `SAVE_FIGURES = true` (both scripts) rewrites the PNG files of `figures/`.

## Results and discussion

All numbers below are printed by the two scripts.

### Part 1: PID controller

**Q1.1: the PID gives a correct tuning.** The plant has poles $-10, -1, +1$: one unstable pole. With $C(s)$ the closed loop $\theta/\theta_c = (4s^2+8s+4)/(0.1s^4+s^3+3.9s^2+7s+4)$ has the poles

| Pole | Damping | Natural frequency |
|---|---|---|
| $-1$ | 1 | 1 rad/s |
| $-2.5 \pm 1.94j$ | 0.79 | 3.16 rad/s |
| $-4$ | 1 | 4 rad/s |

All poles are stable and well damped. The slowest pole ($-1$, time constant 1 s) is compensated by the double zero $-1$ of $C(s)$, so the response is dominated by the $3.16$ rad/s pair. Margins of the open loop $L = C\Sigma$:

- phase margin **39.6°** at 3.75 rad/s, delay margin **0.184 s**,
- gain margin **-11 dB** at 1.12 rad/s. Because the open loop is unstable, this margin is a *lower* margin: the loop stays stable if the gain is multiplied by anything between 0.28 (-11 dB) and infinity (the phase tends to 180° at high frequency, there is no upper crossing).

![Bode plot of L(s) with margins](figures/pid_bode_margins.png)
*Bode plot of $L(s) = C(s)\Sigma(s)$ with the gain and phase margins.*

**Q1.2: Simulink implementation.** $C(s)$ has two zeros and one pole: it is improper and cannot be simulated alone (it would need $\dot\theta$ and $\dot\theta_c$). $L(s) = C(s)\Sigma(s) = (4s^2+8s+4)/(0.1s^4+s^3-0.1s^2-s)$ is strictly proper, so the two are grouped into one transfer-function block (`schema2.slx`). In $L(s)$ the zero $-1$ of $C$ and the pole $-1$ of $\Sigma$ cancel; the unstable pole $+1$ is not cancelled. The step response has a rise time of **0.25 s**, an overshoot of **53.6 %** and a settling time (2 %) of **2.00 s**. The response is fast, but the overshoot is large: it comes from the double zero at $-1$ of $C(s)$, which also acts on the reference ($k_d s\,\theta_c$ term).

![Closed-loop step response](figures/pid_step_response.png)
*Step response of the unity-feedback loop (`schema2.slx`).*

**Q1.3: 4-gain structure.** $C(s) = 0.8(s^2+2s+1)/s = 0.8s + 1.6 + 0.8/s$, so $k_d = 0.8$, $k_p = 1.6$, $k_i = 0.8$. The control law of `sys1.slx` is $\delta_c = k_c\theta_c + \tfrac{k_i}{s}(\theta_c-\theta) - k_p\theta - k_d\dot\theta$. The unity-feedback law is $C(s)(\theta_c-\theta)$, which contains in addition $k_d\dot\theta_c$ (and $k_p\theta_c$ when $k_c = k_p$). The two are therefore equivalent when $k_c = k_p$ and $\dot\theta_c = 0$. `linmod('sys1')` followed by `damp` gives exactly the same poles as the table above ($-4$, $-2.5\pm1.94j$, $-1$), which checks the implementation.

**Q1.4: influence of $k_c$.** The denominator of $\theta/\theta_c$ does not contain $k_c$. The script confirms that the poles are identical for every $k_c$ while the zero $-k_i/k_c$ moves:

| $k_c$ | Closed-loop zero | Overshoot | Settling time (2 %) |
|---|---|---|---|
| 0 | none | 0.0 % | 4.71 s |
| $k_p/4 = 0.4$ | $-2$ | 0.0 % | 4.02 s |
| $k_p/2 = 0.8$ | $-1$ | 0.8 % | **1.58 s** |
| $k_p = 1.6$ | $-0.5$ | 44.0 % | 4.71 s |
| unity feedback $C(s)$ | double zero $-1$ | 53.6 % | 2.00 s |

With $k_c = k_p/2$ the zero at $-1$ cancels the closed-loop pole at $-1$: the response has almost no overshoot (0.8 %) and settles in 1.58 s, close to the 1.5 s specification. A smaller $k_c$ removes the overshoot but slows the response (the slow pole $-1$ is no longer compensated). $k_c = k_p$ puts the zero at $-0.5$, slower than the poles, which creates a 44 % overshoot. $k_c = k_p/2$ is used from then on.

![Influence of kc](figures/kc_influence.png)
*Step response of the 4-gain loop for several $k_c$: same poles, different zeros.*

### Part 2: rate-saturated actuator

**Q2.1: actuator model.** The first-order actuator $1/(1+0.1s)$ is equivalent to $\dot\delta_r = 10(\delta_c - \delta_r)$: the deflection rate is proportional to the deflection error. A real servo-actuator cannot move the surface faster than a maximum rate (hydraulic flow or motor speed limit). Placing the saturation $L = 1$ before the integrator limits the **rate** $\dot\delta_r$ to $\pm 1$ rad/s, not the deflection itself. As long as $|10(\delta_c-\delta_r)| < 1$, the actuator is the linear first-order model. When the error is large, the surface moves at constant rate and the actuator behaves like a pure integrator with a constant input: it introduces a delay that grows with the amplitude of the command. On an unstable plant this extra phase lag can destroy stability.

**Q2.2: time simulations (`sys2.slx`).**

| Step $\theta_c$ | Result | Peak saturation input |
|---|---|---|
| 0.2 | converges | 1.60 |
| 0.5 | converges | 4.00 |
| 0.7 | converges | 5.60 |
| 0.8 | diverges | - |
| 0.9 | diverges | - |

The saturation input is $8\theta_c$ just after the step ($k_c\theta_c$ times the actuator gain 10), so the rate saturates for every step larger than 0.125. Up to $\theta_c = 0.7$ the loop still converges, but with a larger and slower transient than the linear loop (the rate is held at $\pm1$ during the transient). For $\theta_c \geq 0.8$ the oscillation grows and $\theta$ diverges: the plant is unstable and the rate-limited actuator can no longer bring it back. A bisection on the amplitude gives the **critical step $\theta_c^* = 0.7959$**: below it the loop converges, above it the loop diverges.

![sys2 step amplitudes](figures/sys2_step_amplitudes.png)
*Top: $\theta$ for several step amplitudes without anti-windup. Bottom: for $\theta_c = 0.7$ the rate demand reaches 5.6 while the actual rate is limited to $\pm1$.*

**Q2.3: first-harmonic analysis (`sys3.slx`).** $G(s)$ has poles $\{-1, 0, 0, +1\}$ (the PID and actuator integrators and the unstable plant pole). $\operatorname{Im}G(j\omega)$ vanishes at **$\omega_c = 2.646$ rad/s** where $\operatorname{Re}G = -4.286$. The equivalent gain of the saturation on the limit cycle is $N = -1/\operatorname{Re}G = 0.2333$, which gives:

- predicted period $2\pi/\omega_c = $ **2.375 s**,
- predicted amplitude at the saturation input $x_0 = 4L/(\pi N) = 5.457$ (large-amplitude formula) or **5.426** (exact describing function).

$N(x)$ decreases when $x$ increases: if the oscillation grows slightly, the saturation gain drops, the point $-1/N$ moves left along the real axis beyond the crossing, and the oscillation keeps growing. If it shrinks, the gain rises and it decays. The limit cycle is therefore **unstable**: it is the boundary of the stability domain. Small excitations converge, large ones diverge.

![Nyquist plot without anti-windup](figures/nyquist_no_antiwindup.png)
*Nyquist plot of $G$ (no anti-windup) and the critical locus $-1/N(x)$: the crossing gives $\omega_c$ and $x_0$.*

**Q2.4: comparison with the simulations.** At $\theta_c = \theta_c^*$ the trajectory follows the unstable limit cycle for 3 complete periods before the converging and diverging trajectories split:

| | First-harmonic prediction | Simulation (`sys2`, $\theta_c^*$) | Difference |
|---|---|---|---|
| Period | 2.375 s ($\omega$ = 2.646 rad/s) | 2.574 s ($\omega$ = 2.441 rad/s) | +8.4 % |
| Amplitude at the saturation input | 5.426 | 6.115 | +12.7 % |

The simulation confirms the prediction: there is an unstable limit cycle that separates converging and diverging responses, with a period and an amplitude within about 10 % of the first-harmonic values. The amplitude of $\theta$ on this cycle is 0.380 rad around $\theta_c$. The differences come from the first-harmonic approximation: the saturation input is far from sinusoidal (the saturated rate is a square wave) and $G(s)$ contains the integrators and the unstable pole, so the higher harmonics are not well filtered. The critical step amplitude $\theta_c^* \approx 0.80$ also explains why the step $\theta_c = 1$ required by the specification is not feasible without anti-windup.

![Limit cycle near the critical amplitude](figures/sys2_limit_cycle.png)
*Top: responses just below and just above $\theta_c^*$. Bottom: saturation input on the converging trajectory, with the predicted amplitude $\pm x_0$ and the window used for the measurement (dotted lines).*

### Part 3: anti-windup

**Q3.1: analysis model.** In the anti-windup loop the input of the PID integrator becomes $(\theta_c-\theta) - k_{aw}(u_{\text{sat,in}} - u_{\text{sat,out}})$. The analysis model (`sys5.slx` here) is obtained from the simulation model by removing the saturation: its output becomes the model output (the saturation input $10(\delta_c-\delta_r)$), its input the model input (the saturation output, which drives the actuator integrator and the anti-windup sum), and the reference is set to zero. `linmod('sys5')` then gives $G(s)$ for the current $k_{aw}$, with the same sign convention as `sys3` ($k_{aw} = 0$ gives exactly the `sys3` result).

**Q3.2: Nyquist plots versus $k_{aw}$.**

| $k_{aw}$ | Unstable poles of $G$ | $\omega_c$ [rad/s] | $\operatorname{Re}G(j\omega_c)$ | $N$ | $x_0$ |
|---|---|---|---|---|---|
| -0.4 | 2 | 3.751 | -2.466 | 0.4055 | 3.140 |
| -0.2 | 2 | 3.303 | -3.051 | 0.3277 | 3.885 |
| 0 | 1 | 2.646 | -4.286 | 0.2333 | 5.457 |
| 0.1 | 1 | 2.219 | -5.381 | 0.1858 | 6.851 |
| 0.3 | 1 | 1.525 | -6.856 | 0.1459 | 8.729 |
| 0.5 | 1 | 1.291 | -6.000 | 0.1667 | 7.639 |
| 0.9 | 1 | 1.159 | -4.355 | 0.2296 | 5.545 |
| 2 | 1 | 1.082 | -2.679 | 0.3733 | 3.411 |

A positive $k_{aw}$ moves the crossing to the left and lowers its frequency, up to about $k_{aw} = 0.3$; beyond that the crossing comes back towards the origin. **Negative values are harmful**: the feedback through the saturation error then pushes the integrator further in the direction of the windup, the crossing moves towards the origin (smaller $x_0$, smaller stability domain) and $G$ gains a second unstable pole. A negative $k_{aw}$ amplifies the windup instead of compensating it, which is confirmed by the simulation below ($\theta_c^* = 0.538$ for $k_{aw} = -0.2$ instead of 0.796 without anti-windup).

![Nyquist plots versus kaw](figures/nyquist_vs_kaw.png)
*Linear part seen by the saturation for several $k_{aw}$ ($\omega$ = 1 to 50 rad/s); dots: real-axis crossings.*

**Q3.3: optimal gain.** Graphical algorithm: for each $k_{aw}$ on a grid, compute $G$ with `linmod`, find the real-axis crossing, compute $N_{\min}(k_{aw}) = -1/\operatorname{Re}G(j\omega_c)$, plot this curve and take its minimum (largest limit cycle, i.e. largest stability domain predicted by the first-harmonic method). On the grid $k_{aw} \in [0, 1]$ with step 0.025:

- **$k_{aw,opt} = 0.275$**, $N_{\min} = 0.1458$, $x_0 = 8.732$,
- compared with $x_0 = 5.457$ without anti-windup ($k_{aw} = 0$) and $x_0 = 5.198$ for $k_{aw} = 1$.

The optimal anti-windup multiplies the predicted limit-cycle amplitude by 1.6.

![kaw optimisation](figures/kaw_optimisation.png)
*$N_{\min}(k_{aw})$ and the corresponding $x_0$: the optimum is $k_{aw} = 0.275$.*

**Q3.4: time simulations (`sys4.slx`).**

| Step $\theta_c$ | $k_{aw} = 0$ | $k_{aw} = 0.275$ | $k_{aw} = 2$ |
|---|---|---|---|
| 1.0 | diverges | converges, overshoot 3.2 %, settling 2.49 s | converges, overshoot 0.0 %, settling 4.40 s |
| 1.5 | diverges | converges, overshoot 42.0 %, settling 4.98 s | converges, overshoot 0.0 %, settling 4.55 s |
| 3.0 | diverges | diverges | converges, overshoot 0.0 %, settling 4.59 s |

Without anti-windup the step $\theta_c = 1$ diverges. With the optimal gain $k_{aw} = 0.275$ the loop follows $\theta_c = 1$ with a small overshoot (3.2 %) and settles in 2.49 s: the specification of Part 3 is met. While the rate is saturated, the anti-windup term stops the integrator from accumulating the error that the actuator cannot correct, so the controller does not ask for a large reversal of the deflection once $\theta$ reaches $\theta_c$.

![sys4 time responses](figures/sys4_time_responses.png)
*$\theta$ for steps of 1, 1.5 and 3 with $k_{aw} = 0$, $0.275$ and $2$.*

![sys4 actuator signals](figures/sys4_actuator.png)
*Actuator signals for $\theta_c = 1$: without anti-windup the rate stays saturated and the loop diverges; with $k_{aw} = 0.275$ the saturation ends after the transient.*

Critical step amplitude $\theta_c^*$ (bisection, tolerance $10^{-3}$) compared with the first-harmonic $x_0$:

| $k_{aw}$ | -0.2 | 0 | 0.1 | 0.275 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|---|---|
| $\theta_c^*$ (simulation) | 0.538 | 0.796 | 1.059 | 1.834 | 2.925 | 4.271 | 4.659 | 4.721 |
| $x_0$ (first harmonic) | 3.885 | 5.457 | 6.851 | 8.732 | 7.639 | 5.198 | 3.411 | 2.169 |

The simulations agree with the first-harmonic method up to the optimum: between $k_{aw} = -0.2$ and $0.275$ both $x_0$ and $\theta_c^*$ increase. Beyond the optimum they disagree. $x_0$ decreases again, but the largest admissible step keeps increasing (4.66 for $k_{aw} = 2$, 4.72 for $k_{aw} = 5$) and the responses are better damped (no overshoot for $\theta_c = 1.5$ with $k_{aw} = 2$ against 42 % with $k_{aw} = 0.275$). The reasons are:

- the limit-cycle amplitude $x_0$ only gives the size of the stability domain along the periodic orbit, in the direction of the saturation input. The closed loop has 4 states (plant 2, actuator 1, integrator 1). For a system of order greater than 2 the boundary of the domain of attraction is not described by a single amplitude, and a step response is a particular trajectory that may stay far from the limit cycle;
- the first-harmonic approximation is less accurate when the crossing frequency drops (1.08 rad/s for $k_{aw} = 2$), because $G$ filters the harmonics less;
- a large $k_{aw}$ almost freezes the integrator as soon as the actuator saturates. The loop then behaves like a PD controller during the saturated phase, which suits large steps.

The first-harmonic optimum $k_{aw} = 0.275$ meets the specification $\theta_c = 1$ and keeps the best transient for small steps (overshoot 3.2 %, settling time 2.49 s against 4.40 s for $k_{aw} = 2$). A larger gain is preferable if larger steps must be accepted. A rigorous estimate of the stability domain would need a Lyapunov-based analysis (for example sector conditions on the saturation), which is outside the scope of the assignment.

![Stability domain vs kaw](figures/stability_domain_vs_kaw.png)
*Largest step that still converges (simulation) and predicted limit-cycle amplitude versus $k_{aw}$.*

## Scope

**Covered**: every question of the assignment (1.1 to 1.4, 2.1 to 2.4, 3.1 to 3.4), with the numbers printed by the scripts and the figures above.

**Not covered**
- The Lyapunov-based estimate of the stability domain mentioned in the conclusion is not done: the assignment only asks for the first-harmonic analysis and time simulations.
- The scope exports `1.fig` and `2.fig` saved during the original project were removed. The scripts now produce the same time responses directly (`sys2_step_amplitudes.png`, `sys2_limit_cycle.png`, `sys4_time_responses.png`, `sys4_actuator.png`).

## Files provided by the course

The assignment statement (J.-M. Biannic and P. Mouyon, ISAE-SUPAERO) is not included. Its block diagrams and the MATLAB snippets of its Section 4 (`linmod`/`nyquist` usage) guided the structure of the scripts. The Simulink models were built by the student. Root Outports for the actuator signals were added to `sys2.slx` and `sys4.slx` so the scripts can plot them (models saved in R2021b format).
