# Spacecraft Rendezvous: Optimal Approach, LQG and H∞ Control

## Context

Design project (*Bureau d'Études*) for the course **Commande des systèmes** (control systems) at **ISAE-SUPAERO**, 2022. Written in MATLAB/Simulink by Santo Mancuso.

A module M approaches a space station S on a circular orbit. The project first computes a minimum-energy rendezvous trajectory with optimal control theory (Pontryagin maximum principle). It then designs station-keeping controllers for the terminal phase, 10 m from the station (LQ, LQG, LQG/LTR, structured H∞), and simulates the final docking manoeuvre in Simulink.

## Objective

1. Write the relative dynamics in state-space form and check controllability with a single thrust direction.
2. Find the open-loop and closed-loop minimum-energy command that achieves rendezvous $X(T)=0$ at $T = T_{orb}/4$, and the largest initial distance reachable with an energy budget of 1.
3. Stabilise the module around $X_1 = [0,\,-10,\,0,\,0]^T$ and reject disturbances with LQ, LQG and LQG/LTR controllers, and compare their stability margins.
4. Synthesise a decoupled structured H∞ controller $K_\infty = \mathrm{diag}(K_z, K_x)$ against frequency templates, and analyse margins, cross-couplings and the performance/roll-off trade-off.
5. Simulate a slow docking manoeuvre (from $x = -10$ m to $x = 0$ in 1000 s) with $K_\infty$ in Simulink.

## Folder structure

```
spacecraft-rendezvous-lqg/
├── README.md
├── src/
│   ├── rendezvous_main.m        Main script: Part 1 (optimal rendezvous), Part 2 (LQ, LQG, LTR, H∞), docking
│   ├── build_docking_model.m    Builds models/simu_docking.slx programmatically (Section 2.3)
│   ├── lqg_hinf_training.m      Practice runs (toy LQR, first LQG/H∞ settings)
│   └── lqg_siso_example.m       LQG warm-up on a 3-state SISO plant (uses data/problemeLQG.mat)
├── models/
│   └── simu_docking.slx         Docking closed loop: reference, CW plant, Kz, Kx (saved in R2021b format)
├── figures/                     Key result figures (written when SAVE_FIGURES = true)
└── data/
    └── problemeLQG.mat          Provided by the course: G (ss), Kc (1x3), Kf (1x3)
```

## How to run

- MATLAB **R2021b or later** with **Simulink**, **Control System Toolbox** (`lqr`, `norm(sys, Inf)`, `tunableTF`, `systune`, `viewGoal`) and **Symbolic Math Toolbox** (Part 1).

```matlab
run('src/rendezvous_main.m')     % main project, 3 to 7 min (Part 1 symbolic, 9 systune runs, Simulink)
SAVE_FIGURES = true; run('src/rendezvous_main.m')   % same, and export the key figures to figures/
run('src/lqg_siso_example.m')    % loads data/problemeLQG.mat automatically
run('src/lqg_hinf_training.m')   % standalone practice script
build_docking_model([], 'figures/p2_simulink_docking_model.png')  % (re)create the model and its picture
```

The docking model reads `A, B, C, D, X1, Kz_num, Kz_den, Kx_num, Kx_den` from the workspace of `rendezvous_main.m`, so it always uses the controller of the current run. `rendezvous_main.m` builds the model automatically if `models/simu_docking.slx` is missing (or if `REBUILD_MODEL = true` in the docking section). All three scripts run without errors or warnings in R2026b: `rendezvous_main.m` in 290 to 440 s depending on the machine load (23 figures), `lqg_hinf_training.m` in about 70 s, `lqg_siso_example.m` in about 35 s.

## Model

The state is $X = [z,\,x,\,\dot z,\,\dot x]^T$ (radial, tangential) and the input is $u = [\varphi_z,\,\varphi_x]^T$ (specific thrust, m/s²). $\omega = 2\pi/T_{orb} = 1.1636\cdot10^{-3}$ rad/s with $T_{orb} = 5400$ s.

---

## Part 1: optimal approach trajectory

**Q1. State-space form.** From $\ddot x - 2\omega\dot z = \varphi_x$ and $\ddot z + 2\omega\dot x - 3\omega^2 z = \varphi_z$:

$$
\dot X = \begin{bmatrix}0&0&1&0\\0&0&0&1\\3\omega^2&0&0&-2\omega\\0&0&2\omega&0\end{bmatrix}X
+ \begin{bmatrix}0&0\\0&0\\1&0\\0&1\end{bmatrix}u
$$

**Q2. Controllability.**

| Thrust used | rank of $[B, AB, A^2B, A^3B]$ (numerical) | smallest singular value | symbolic rank (any $\omega \neq 0$) |
|---|---|---|---|
| a) radial $\varphi_z$ only | 3 / 4 | 4.7e-25 | 3 |
| b) tangential $\varphi_x$ only | 4 / 4 | 9.5e-09 | 4 |

With $\varphi_z$ alone the quantity $\dot x - 2\omega z$ is conserved ($\frac{d}{dt}(\dot x - 2\omega z) = 2\omega\dot z - 2\omega\dot z = 0$), so the along-track drift cannot be controlled. The tangential thrust $\varphi_x$ alone makes the system controllable, so **only $\varphi_x$ is used** in Part 1 ($B = [0,0,0,1]^T$).

**Q3.1 Hamiltonian** (criterion $C = \int_0^T \tfrac12 u^2 dt$, maximum principle written with $-\tfrac12u^2$):

$$H(X, u, \psi) = -\tfrac12 u^2 + \psi^T (AX + Bu)$$

**Q3.2 Adjoint vector.** $\dot\psi = -\partial H/\partial X = -A^T\psi$, independent of $X$ and $u$, so $\psi(t) = e^{-A^Tt}\psi_0$.

**Q3.3 Optimal command.** $\partial H/\partial u = -u + B^T\psi = 0$ (and $\partial^2H/\partial u^2 = -1 < 0$, a maximum), so

$$\hat u(t) = B^T e^{-A^Tt}\psi_0 = D(t)^T\psi_0, \qquad D(t) = e^{-At}B \qquad \text{(Eq. 2)}$$

**Q3.4 Optimal state.** $X(t) = e^{At}\big(X_0 + \int_0^t e^{-A\tau}BB^Te^{-A^T\tau}d\tau\,\psi_0\big)$, i.e.

$$X(t) = e^{At}\big(X_0 + C(t)\psi_0\big), \qquad C(t) = \int_0^t D(\tau)D(\tau)^T d\tau \qquad \text{(Eq. 3)}$$

**Q3.5 Two-point boundary problem.** $X(T) = 0 \Rightarrow \psi_0 = -C(T)^{-1}X_0$ (C(T) is invertible because the pair $(A, B)$ is controllable), hence

$$\hat u_{BO}(t) = -D(t)^T C(T)^{-1} X_0, \qquad X(t) = e^{At}\big(I - C(t)C(T)^{-1}\big)X_0$$

**Q3.6 Closed-loop form.** Applying Q3.5 from the current time and state (or eliminating $\psi_0$ between Eq. 2 and Eq. 3: $e^{-At}X(t) = -(C(T) - C(t))\psi_0$):

$$\hat u(t) = -B^T e^{-A^Tt}\big(C(T) - C(t)\big)^{-1} e^{-At} X(t)$$

The gain is time varying and tends to infinity when $t \to T$. The script integrates this law with `ode45` up to $0.99\,T$ (case 1) and compares it with the open-loop solution: the maximum state difference is 2.1e-05 m on $x$ (7.5e-07 m on $z$) and the maximum command difference is 3.7e-05 m/s², so both forms give the same trajectory. At $t = 0.99\,T = 1336.5$ s the closed-loop state is $[-0.057;\,-5.35;\,0.012;\,0.78]$, still converging to 0 in the last 13.5 s.

**Q3.7 Revenue and criterion.** Along the optimal trajectory $\frac{d}{dt}(\psi^TX) = -\psi^TAX + \psi^T(AX + Bu) = \psi^TBu = u^2$, and $X(T) = 0$, so

$$R(t) = \int_t^T \tfrac12 u^2 d\tau = -\tfrac12\,\psi(t)^T X(t), \qquad C^\star = R(0) = -\tfrac12\,\psi_0^T X_0 = \tfrac12 X_0^T C(T)^{-1} X_0$$

Case 1: $-\tfrac12\psi_0^TX_0 = 0.353844$, $R(0) = 0.353844$, numerical $\int_0^T u^2/2 = 0.353854$, $R(T) = 9.1\cdot10^{-13}$. The Hamiltonian stays constant at $1.8637\cdot10^{-3}$ (variation 4.4e-15), as expected for an autonomous problem (H does not depend explicitly on t).

![Revenue and Hamiltonian](figures/p1_revenue_hamiltonian_case1.png)
*R(t) from the adjoint formula and from the numerical integral of u²/2 (overlaid), and the constant Hamiltonian.*

![Closed-loop optimal command](figures/p1_closed_loop_case1.png)
*Q3.6: closed-loop optimal command (red dashed) on top of the open-loop solution (blue), case 1.*

**Q4.1 / Q4.2 Symbolic computation.** `A`, `B`, `Ea_t` $= e^{At}$, `Ema_t` $= e^{-At}$, `D_t`, `C_t` are built with symbolic `w`, `t`, `T` (`expm`, `int`), then instantiated with $\omega = 2\pi/5400$ and $T = T_{orb}/4 = 1350$ s:

$$
C(T) = \begin{bmatrix}
9.04459\cdot10^{8} & 1.43306\cdot10^{7} & -1.47726\cdot10^{6} & 1.26156\cdot10^{6}\\
1.43306\cdot10^{7} & 1.22978\cdot10^{8} & -2.09170\cdot10^{5} & -1.87427\cdot10^{5}\\
-1.47726\cdot10^{6} & -2.09170\cdot10^{5} & 2.70000\cdot10^{3} & -1.71887\cdot10^{3}\\
1.26156\cdot10^{6} & -1.87427\cdot10^{5} & -1.71887\cdot10^{3} & 2.32352\cdot10^{3}
\end{bmatrix}
$$

The entries span six orders of magnitude, which is why the numerical inversion of $C(T) - C(t)$ in Q3.6 is badly scaled (the expected warnings are silenced only inside that integration).

**Q4.3 Four initial conditions.** The trajectories are evaluated exactly from the symbolic expressions ($X(T)$ is below 1e-59 m in all cases).

| Case | $X_0$ | $\psi_0$ | Energy $C$ | max $\lvert\varphi_x\rvert$ (m/s²) |
|---|---|---|---|---|
| 1 | $x(0) = 1000$ m | $[-9.40\cdot10^{-4};\,-7.08\cdot10^{-4};\,-0.530;\,0.0611]$ | 0.3538 | 0.0611 |
| 2 | $x(0) = -1000$ m | opposite of case 1 | 0.3538 | 0.0611 |
| 3 | $z(0) = 1000$ m | $[-1.33\cdot10^{-3};\,-9.40\cdot10^{-4};\,-0.736;\,0.102]$ | **0.6652** | 0.1023 |
| 4 | $z(0) = -1000$ m | opposite of case 3 | **0.6652** | 0.1023 |

The energy is the quadratic form $\tfrac12X_0^TC(T)^{-1}X_0$, so opposite initial conditions cost the same. **The radial offsets (cases 3 and 4) need the most energy** (0.6652, about 1.9 times cases 1 and 2): a radial offset is on a different orbit, so the module has to change its orbital energy with a tangential thrust only, and the free motion makes it drift along-track by more than 2 km before coming back (see the orbital-plane plot).

**Maximum distance with energy 1** (on the station orbit, zero relative velocity): the script increases $x(0)$ in 20 m steps and finds the limit between 1680 and 1700 m. Since the energy scales with $x(0)^2$, the exact value is $|x(0)|_{max} = 1000/\sqrt{0.3538} = $ **1681.1 m**.

![Case 1](figures/p1_optimal_case1.png)
*Case 1, x(0) = 1000 m: states (velocities ×100), optimal command and trajectory in the orbital plane.*

![Case 3](figures/p1_optimal_case3.png)
*Case 3, z(0) = 1000 m: the most expensive case.*

Cases 2 and 4 are mirror images: [case 2](figures/p1_optimal_case2.png), [case 4](figures/p1_optimal_case4.png).

---

## Part 2: relative position control around $X_1$

**Equilibrium.** $AX_1 + Bu_1 = [0;0;0;0]$ with $X_1 = [0,-10,0,0]^T$ and $u_1 = 0$: any point with $z = 0$ and zero relative velocity is an equilibrium (same orbit, same phase drift). The variational model $\delta X = X - X_1$, $\delta u = u - u_1 = u$ therefore has the **same matrices** $A$, $B$, with measured output $y = [z,\ \delta x]^T$.

### 2.1a LQ state feedback

$Q = \mathrm{diag}(0.01, 0.01, 0, 0)$, $R = I_2$:

$$K_c = \begin{bmatrix}0.10000 & 0.00052 & 0.44722 & 0\\ -0.00052 & 0.10000 & 0 & 0.44721\end{bmatrix}$$

Closed-loop poles: $-0.224 \pm 0.225j$ and $-0.224 \pm 0.222j$ (damping 0.705/0.709, $\omega_n$ = 0.317/0.315 rad/s). The orbital coupling is very weak at this time scale ($\omega \ll 0.3$ rad/s), so each axis behaves like an LQ-controlled double integrator: $\omega_n = (q/r)^{1/4} = 0.316$ rad/s and $\zeta = \sqrt2/2$.

| Loop (other loop closed) | Gain margin | Phase margin | Delay margin |
|---|---|---|---|
| z | -87.8 dB at 0 rad/s (gain reduction), no upper limit | 65.5° at 0.491 rad/s | 2.33 s |
| x | infinite | 65.5° at 0.491 rad/s | 2.33 s |

Multivariable modulus margin $1/\|(I + K_c(sI-A)^{-1}B)^{-1}\|_\infty$ = **1.000**. This is the LQ guarantee (Kalman inequality with $R = I$): modulus margin 1, phase margin ≥ 60°, gain margin $[-6\ \text{dB}, +\infty)$. The -87.8 dB lower gain margin on z comes from the unstable radial mode $3\omega^2$ of the open loop.

### 2.1b LQG

Measured outputs $x, z$, measurement noise PSD $V = I_2$, input noise $W = 0.1\,I_2$ (i.e. $0.1\,BB^T$ on the state):

$$K_f = \begin{bmatrix}0.79527 & 0\\ 0 & 0.79527\\ 0.31623 & -0.00093\\ 0.00093 & 0.31623\end{bmatrix}$$

Estimator poles: $-0.398 \pm 0.399j$, $-0.398 \pm 0.396j$ ($\omega_n$ = 0.563 rad/s, $\zeta = 0.707$), about 1.8 times faster than the LQ poles.

**Separation principle.** The 8 poles of the LQG closed loop are the 4 LQ poles plus the 4 estimator poles (maximum distance 1.8e-15).

| LQG loop | Gain margin | Phase margin | Delay margin |
|---|---|---|---|
| z | 10.5 dB at 0.771 rad/s (and -80.1 dB at 0) | **35.5°** at 0.312 rad/s | 1.98 s |
| x | 10.5 dB at 0.771 rad/s | **35.5°** at 0.312 rad/s | 1.98 s |

Modulus margin **0.524**. The LQG controller loses the LQ guarantees (phase margin from 65.5° to 35.5°, modulus margin from 1.0 to 0.52): the estimator adds phase lag around the crossover frequency, and LQG has no guaranteed margins. The Bode plot of $K_{LQG}(s)$ is in the figure below (blue curves): almost diagonal (off-diagonal terms more than 40 dB below the diagonal ones); the diagonal terms have a nearly constant gain at low frequency, a peak near 1 rad/s and a -20 dB/dec roll-off.

### 2.1c LQG/LTR

$W = 0.1\rho\,I_2$ is increased in steps of 1 until both phase margins exceed 45°: **$\rho = 26$**.

| LQG/LTR loop | Gain margin | Phase margin | Delay margin |
|---|---|---|---|
| z | 14.4 dB at 1.45 rad/s | **45.04°** at 0.393 rad/s | 2.00 s |
| x | 14.4 dB at 1.45 rad/s | **45.04°** at 0.393 rad/s | 2.00 s |

Modulus margin **0.671**. The estimator poles move to $\omega_n$ = 1.27 rad/s: a faster filter recovers part of the LQ loop transfer at the plant input. The price is a controller with a higher gain at high frequency (red curves): it amplifies measurement noise more. Compared with the template $G_{rl}$ of Section 2.2, the diagonal terms of $K_{LQG/LTR}$ violate it by **+37.2 dB** (their roll-off is only -20 dB/dec instead of -40 dB/dec), while the off-diagonal terms satisfy it (-60.9 dB).

![LQG vs LQG/LTR](figures/p2_bode_lqg_vs_ltr.png)
*Frequency response of $K_{LQG}$ (ρ = 1) and $K_{LQG/LTR}$ (ρ = 26).*

![LTR vs Grl](figures/p2_ltr_vs_grl_template.png)
*Elements of $K_{LQG/LTR}$ against the controller template $G_{rl}$: the diagonal terms exceed it above about 20 rad/s.*

### 2.2 Structured H∞ synthesis

$K_z$ and $K_x$ are `tunableTF` with 1 zero and 3 poles (relative degree 2). The standard problem is $P = [A, [B\ B], [C; C], 0]$, closed with `lft` (positive feedback, $u = K_\infty y$). The four templates are hard goals of `systune` (`TuningGoal.Gain`): $|F_l(1,1)|, |F_l(2,2)| \le |G_{perf}|$ with $\omega_{perf} = 0.3$ rad/s and $|K_z|, |K_x| \le |G_{rl}|$ with $\omega_{rl} = 5$ rad/s.

Result:

$$K_z(s) = \frac{-17.859\,(s+0.1856)}{(s+9.802)(s^2+2.711s+5.015)},\qquad K_x(s) = \frac{-17.858\,(s+0.1855)}{(s+9.78)(s^2+2.717s+5.025)}$$

- **Templates (viewGoal).** The normalized value of all four goals is **1.3356** (systune balances them): each template is exceeded by $20\log_{10}1.3356 = 2.5$ dB. The peak rejection gain is 14.83 against 11.11 for $|G_{perf}(0)| = 1/\omega_{perf}^2$. With this controller order the templates, as specified, cannot be met exactly; the best compromise is 2.5 dB above them.
- **Margins.** Phase margin **50.2°** on both channels (at 0.403 rad/s), gain margin 14.8 dB (at 1.87 rad/s), delay margin 2.18 s, modulus margin **0.747**: better than LQG/LTR (45.0°, 0.671), with a controller that rolls off at -40 dB/dec.
- **Couplings.** $\|F_l(2,1)\|_\infty = \|F_l(1,2)\|_\infty = 0.089$, against 14.83 for the diagonal terms: the couplings are 44 dB below the direct rejection, so the decoupled design is justified.

![H-infinity goals](figures/p2_hinf_goals.png)
*viewGoal for ω_perf = 0.3 rad/s: rejection functions (top) and controllers (bottom) against their templates.*

**Trade-off when $\omega_{perf}$ gets close to $\omega_{rl}$** ($\omega_{rl} = 5$ rad/s):

| $\omega_{perf}$ (rad/s) | 0.3 | 0.5 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|
| normalized goal (≤ 1 means met) | 1.336 | 1.746 | 3.006 | 5.954 | 9.259 | 12.869 |

A faster rejection needs a high controller gain up to $\omega_{perf}$, while $G_{rl}$ limits the gain to -6 dB and forces a roll-off above $\omega_{rl}$. When the two frequencies get closer there is no room left between them and the violation grows quickly (22 dB at $\omega_{perf} = 4$ rad/s).

![wperf = 4](figures/p2_hinf_goals_wperf4.png)
*viewGoal for ω_perf = 4 rad/s: the rejection templates are far out of reach.*

**Annex question: couplings in the constraints.** The simplest way is to add gain goals on the off-diagonal transfers, $|F_l(1,2)|, |F_l(2,1)| \le 0.01$ (`TuningGoal.Gain('w_z','z_x',0.01)` and `('w_x','z_z',0.01)`), which is what the script does. Another simple option is a single MIMO goal on the whole $2\times2$ transfer ($\bar\sigma(F_l) \le |G_{perf}|$). With the coupling goals:

- normalized value of all six goals: 1.8163 (worse than 1.3356: the problem is more constrained);
- couplings reduced from 0.089 to **0.0182** (-13.8 dB);
- direct rejection peaks: 20.16 on z, 6.37 on x;
- margins: phase 42.9° (z) and 37.5° (x), gain 11.7 dB, delay 1.0 s, modulus margin 0.550. The better decoupling is paid in robustness and in direct rejection on z.

$$K_z(s) = \frac{-23.156\,(s+0.06057)}{(s+1.284)(s^2+7.03s+22.01)},\qquad K_x(s) = \frac{-23.467\,(s+0.2454)}{(s+2.356)(s^2+6.851s+15.56)}$$

![Coupling goals](figures/p2_hinf_goals_coupling.png)
*viewGoal with the two additional coupling goals (R5, R6).*

### 2.3 Docking (Simulink)

`src/build_docking_model.m` builds `models/simu_docking.slx` with `new_system`/`add_block`/`add_line`:

- reference $x_c(t) = -10 + t/100$ saturated at 0 (Ramp + Saturation, so $x_c = 0$ for $t \ge 1000$ s), $z_c = 0$;
- error $e = y - y_c$ and controller $u = K_\infty e$ (Transfer Fcn blocks $K_z$, $K_x$), positive feedback as in the `lft` synthesis;
- Clohessy-Wiltshire plant (State-Space block, $A, B, C, D$) started at $X_1$; since $u_1 = 0$ the absolute and variational models are the same;
- $x$, $z$, $\varphi_x$, $\varphi_z$ and $x_c$ logged with To Workspace blocks, read from `sim(..., 'ReturnWorkspaceOutputs', 'on')`.

![Simulink model](figures/p2_simulink_docking_model.png)
*The docking model generated by build_docking_model.m.*

The controller is the last H∞ design (with coupling goals). Results over 1500 s:

| | $K_\infty$ (Simulink) | LQG/LTR (lsim) |
|---|---|---|
| $x(1000\text{ s})$ | 0.0000 m | 0.0000 m |
| max $\lvert x - x_c\rvert$, whole run | 0.0153 m | 0.0225 m |
| max $\lvert x - x_c\rvert$, 200 to 1000 s | 0.0000 m | 0.0000 m |
| max $\lvert z\rvert$ | 4.7e-04 m | 3.9e-04 m |
| max $\lvert\varphi_x\rvert$ | 6.0e-03 m/s² | 3.7e-03 m/s² |

The module follows the ramp without steady error (the tangential channel contains a double integrator, so a ramp is tracked with zero static error) and stops at the station. The only errors are short transients of about 2 cm when the reference velocity jumps (t = 0 and t = 1000 s). During the ramp the Coriolis term $2\omega\dot x$ shifts $z$ by a constant 0.47 mm. The pure-MATLAB `lsim` simulation of the same loop agrees with Simulink within 4.1e-05 m on $x$ and 2.5e-05 m/s² on $\varphi_x$.

![Docking](figures/p2_docking.png)
*Docking with K∞ (Simulink and lsim cross-check) and with LQG/LTR.*

**Annex question (2.3): optimal law ending at $X_1$.** $X_1$ is an equilibrium, so $\delta X = X - X_1$ obeys $\delta\dot X = A\delta X + Bu$. Applying the Q3.6 law to $\delta X$,
$\hat u(t) = -B^Te^{-A^Tt}(C(T) - C(t))^{-1}e^{-At}(X(t) - X_1)$, brings the module to $X(T) = X_1$. Simulated from $x(0) = 1000$ m: it matches the open-loop solution within 2.0e-05 m, costs 0.360957 (instead of 0.353844 to reach 0, because the module travels 1010 m instead of 1000 m) and reaches $x = -15.40$ m at $0.99\,T$ while still converging.

![Closed loop to X1](figures/p1_closed_loop_to_X1.png)
*Closed-loop optimal command that ends at X1 = [0, -10, 0, 0].*

---

## Warm-up scripts

- `lqg_siso_example.m`: LQG on the 3-state SISO plant of `problemeLQG.mat`. The 6 closed-loop poles are the 3 state-feedback poles ($-0.291$, $-0.546 \pm 0.889j$) plus the 3 estimator poles ($-6.16$, $-0.942 \pm 0.607j$), which illustrates the separation principle. Margins: gain 23.94 (27.6 dB) at 3.07 rad/s, phase 82.2° at 0.247 rad/s, delay 5.82 s, modulus margin 0.882.
- `lqg_hinf_training.m`: first trials (LQR on an unstable 2-state toy plant, LQ/LQG with identity weights and $W = 0.01BB^T$, systune with other templates). With a 2-zero/3-pole controller, a band-pass performance template and $G_{rl} = 10/s$, systune reaches a normalized goal value of 1.2155 and reports closed-loop poles that are only marginally stable (decay rate near 1e-07).

## Files provided by the course

- `data/problemeLQG.mat`: plant and gains for the SISO LQG warm-up exercise.
- The assignment statement (not included) defines the model, the weights and the templates. The Part 1 trajectory and plot code is based on a template distributed with the assignment.
- The original Simulink models of the course (`simu_Docking_Hinf`, `simu_Docking_LQG`) are not available; `models/simu_docking.slx` is a new model generated by `build_docking_model.m`.

## Scope

Every question of the assignment is answered above (Q1 to Q4.3 with Q3.6/Q3.7, the equilibrium and variational model, 2.1 a to c, 2.2 with the trade-off and the coupling annex, 2.3 and its annex). Not covered:

- The LQG/LTR docking is simulated with `lsim` only (the Simulink model holds the decoupled $K_\infty$ structure).
- The H∞ templates are not met exactly (normalized value 1.34, i.e. 2.5 dB above them) with the controller structure imposed by the assignment; a higher-order controller or relaxed templates were not tried.
