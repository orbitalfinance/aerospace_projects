# Spacecraft Rendezvous: Optimal Approach, LQG and H∞ Control

## Context

Design project (*Bureau d'Études*) for the course **Commande des systèmes** (control systems) at **ISAE-SUPAERO**, 2022. Written in MATLAB by Santo Mancuso.

A module M approaches a space station S on a circular orbit. The project first computes a minimum-energy open-loop rendezvous trajectory with optimal control theory. It then designs station-keeping controllers for the terminal phase, 10 m from the station: LQ, LQG, LQG/LTR and a structured H∞ controller.

## Objective

1. Write the relative dynamics in state-space form and check controllability with a single thrust direction.
2. Use Pontryagin's maximum principle to find the open-loop command that achieves rendezvous $X(T)=0$ at $T = T_{orb}/4$ with minimum energy. Find the largest initial distance that can be covered with an energy budget of 1.
3. Stabilise the module around $X_1 = [0,\,-10,\,0,\,0]^T$ and reject disturbances with LQ, LQG and LQG/LTR controllers, and compare their stability margins.
4. Synthesise a decoupled structured H∞ controller $K_\infty = \mathrm{diag}(K_z, K_x)$ against frequency templates, and analyse the margins and cross-couplings.
5. Simulate a slow docking manoeuvre (from $x = -10$ m to $x = 0$ in 1000 s) with $K_\infty$.

## Method

**Model (Clohessy-Wiltshire / Hill equations in the orbital plane).** The state is $X = [z,\,x,\,\dot z,\,\dot x]^T$ and the input is $u = [\varphi_z,\,\varphi_x]^T$ (radial and tangential specific thrust). The orbital rate is $\omega = 2\pi/T_{orb}$ with $T_{orb} = 5400$ s.

$$
\ddot x - 2\omega\dot z = \varphi_x,\qquad
\ddot z + 2\omega\dot x - 3\omega^2 z = \varphi_z
\quad\Longrightarrow\quad
A=\begin{bmatrix}0&0&1&0\\0&0&0&1\\3\omega^2&0&0&-2\omega\\0&0&2\omega&0\end{bmatrix}
$$

The system is controllable with the tangential thrust $\varphi_x$ alone but not with the radial thrust $\varphi_z$ alone, so Part 1 uses only $\varphi_x$.

**Minimum-energy rendezvous.** The criterion is $J = \tfrac12\int_0^T u^2\,dt$. With $D(t) = e^{-At}B$ and $C(t) = \int_0^t D D^T d\tau$:

$$
\psi_0 = -C(T)^{-1}X_0,\qquad
u^\star(t) = D(t)^T\psi_0,\qquad
X(t) = e^{At}\big(X_0 + C(t)\psi_0\big),\qquad
J = -\tfrac12\,\psi_0^T X_0
$$

These expressions are computed symbolically (Symbolic Math Toolbox) and evaluated for four initial conditions.

**Closed-loop optimal command (Q3.6).** Since $e^{-At}X(t) = -\big(C(T)-C(t)\big)\psi_0$, the same optimal command can be written as a time-varying state feedback:

$$
u^\star(t) = -B^T e^{-A^Tt}\big(C(T)-C(t)\big)^{-1}e^{-At}X(t)
$$

The gain becomes infinite at $t = T$, so the script integrates this closed loop with `ode45` up to $0.99\,T$ for case 1 and compares it with the open-loop trajectory and command. Because $X_1 = [0,-10,0,0]^T$ is an equilibrium, replacing $X(t)$ by $X(t) - X_1$ gives a closed-loop command that ends at $X_1$ (annex question). This variant is also simulated.

**Revenue and criterion (Q3.7).** $R(t) = \int_t^T \tfrac12 u^2\,d\tau = -\tfrac12\,\psi(t)^TX(t)$ with $\psi(t) = e^{-A^Tt}\psi_0$, so $J = R(0) = -\tfrac12\,\psi_0^TX_0$. The script plots $R(t)$ next to a numerical integral of $u^2/2$. It also plots the Hamiltonian $H = -\tfrac12u^2 + \psi^T(AX+Bu)$, which should stay constant because the problem is autonomous.

**LQ / LQG / LTR.**
- LQ state feedback with `lqr`, $Q = \mathrm{diag}(0.01, 0.01, 0, 0)$ and $R = I_2$.
- Kalman gain from the dual LQ problem, with input noise $W = 0.1\,BB^T$ and measurement noise $V = I_2$ (only $x$ and $z$ are measured).
- Loop transfer recovery by scaling the state noise $W = 0.1\rho\,BB^T$. A loop increases $\rho$ in steps of 1 until both single-loop phase margins exceed 45°, then prints the $\rho$ it chose. Each element of $K_{LQG/LTR}$ is then compared with the controller template $G_{rl}$ of the H∞ section (optional question of the assignment).
- Single-loop margins are computed by opening one channel while the other stays closed. The multivariable modulus margin is $1/\|(I+KG)^{-1}\|_\infty$.

**Structured H∞.** `tunableTF` controllers (relative degree 2: 1 zero, 3 poles, as in the assignment) are tuned with `systune`. The constraints are templates on the rejection functions $w_z\to z$ and $w_x\to x$, roll-off templates on $K_z$ and $K_x$, and, in a last step, gain limits on the cross-couplings.

**Docking (Section 2.3).** The assignment asks for a Simulink model. The original models are not available, so the script simulates the same closed loop in MATLAB instead. It connects the plant to $K_\infty$ from the last `systune` run with `connect`, using $u = K_\infty(y - y_c)$ (positive-feedback convention of `lft`). It then runs `lsim` over 1500 s with the reference $x_c(t) = -10 + t/100$ for $t < 1000$ s and $x_c = 0$ afterwards. The plots show $x$ with $x_c$, $z$, and both commands.

## Folder structure

```
spacecraft-rendezvous-lqg/
├── README.md
├── src/
│   ├── rendezvous_main.m      Main script: optimal rendezvous (symbolic + closed loop), LQ, LQG, LQG/LTR, H∞, docking
│   ├── lqg_hinf_training.m    Practice runs (toy LQR, first LQG/H∞ settings)
│   └── lqg_siso_example.m     LQG warm-up on a 3-state SISO plant (uses data/problemeLQG.mat)
└── data/
    └── problemeLQG.mat        Provided by the course: G (ss), Kc (1x3), Kf (1x3)
```

## How to run

- MATLAB **R2021b or later**.
- Toolboxes: **Control System Toolbox** (`lqr`, `norm(sys, Inf)`, `tunableTF`, `systune`, `TuningGoal`, `viewGoal`) and **Symbolic Math Toolbox** (`rendezvous_main.m`, Part 1).

```matlab
run('src/rendezvous_main.m')     % main project (Part 1 is symbolic and takes a while)
run('src/lqg_siso_example.m')    % loads data/problemeLQG.mat automatically
run('src/lqg_hinf_training.m')   % standalone practice script
```

All three scripts are independent and start with `clear; close all; clc`.

## Key results

The scripts print or plot the following:
- **Controllability.** The script prints the rank of the controllability matrix with $\varphi_z$ only and with $\varphi_x$ only, both numerically (`ctrb`) and symbolically. Only the tangential thrust $\varphi_x$ makes the system controllable, so it is the one used for the optimal approach.
- **Equilibrium.** The script prints $AX_1 + Bu_1$ for $X_1 = [0,-10,0,0]^T$ and $u_1 = 0$, which confirms that $X_1$ is an equilibrium.
- **Optimal approach.** The script plots the state, command and in-plane trajectories and prints the consumed energy for the initial conditions $x(0)=1000$ m, $x(0)=-1000$ m, $z(0)=1000$ m and $z(0)=-1000$ m, then names the case that uses the most energy. It also searches, in 20 m steps, for the maximum initial along-track distance $|x(0)|_{\max}$ that can be covered with an energy budget of 1.
- **Closed-loop optimal command.** For case 1, the script prints the maximum difference between the closed-loop and open-loop states and commands, and overlays both in a figure. It does the same for the variant that ends at $X_1$.
- **Revenue and criterion.** The script prints $J = -\tfrac12\psi_0^TX_0$, $R(0)$, the numerical integral of $u^2/2$ and the variation of the Hamiltonian. It also plots $R(t)$ and $H(t)$.
- **LQ → LQG.** The script checks the separation principle: the LQG closed-loop poles are the union of the LQ and Kalman-filter poles. It prints the single-loop margins on the $x$ and $z$ channels and the multivariable modulus margin for comparison with the LQ state feedback.
- **LQG/LTR.** The script searches for the state-noise scaling $\rho$ and prints the value it found with both phase margins. The student's original hand search gave $\rho = 26$. The Bode plots of $K_{LQG}$ before and after LTR are overlaid. The script also prints, for each element of $K_{LQG/LTR}$, whether it violates the template $G_{rl}$, and plots both.
- **H∞.** The script plots how well the tuned controller meets the templates (`viewGoal`) and prints its margins and cross-coupling peak gains. It then repeats the synthesis with $\omega_{perf} = 4$ rad/s, close to $\omega_{rl} = 5$ rad/s, to show that the trade-off becomes harder. A last synthesis adds gain constraints on $w_z\to x$ and $w_x\to z$ to reduce the cross-coupling. This is the answer to the annex question on cross-couplings.
- **Docking.** The script prints whether the docking closed loop is stable, $x$ at 1000 s and 1500 s, the maximum tracking error and the peak commands, and plots the docking manoeuvre.

## Files provided by the course

- `data/problemeLQG.mat`: plant and gains for the SISO LQG warm-up exercise.
- The assignment statement (not included) defines the model, the weights and the templates. The Part 1 trajectory/plot code appears to be based on a template distributed with the assignment.
- The docking part (Section 2.3) originally used the Simulink models `simu_Docking_Hinf` and `simu_Docking_LQG`, which are **not available**. The assignment asks for a Simulink model. `rendezvous_main.m` now runs an equivalent MATLAB simulation of the $K_\infty$ closed loop with `lsim` instead.

## Scope

**Covered by the scripts**
- State-space model, controllability with a single thrust (Q1, Q2).
- Minimum-energy open-loop rendezvous, symbolic derivation, four initial cases, the case with the largest energy, and $|x(0)|_{\max}$ (Q3.1 to Q3.5, Q4).
- Closed-loop form of the optimal command, checked against the open-loop solution (Q3.6).
- Revenue $R(t)$, Hamiltonian and criterion value (Q3.7).
- Equilibrium check of $X_1$ and variational model (Section 2).
- LQ, LQG and LQG/LTR, with the $\rho$ search and the check against the $G_{rl}$ template (Section 2.1).
- Structured H∞ synthesis, margins, cross-couplings, harder trade-off when $\omega_{perf}$ gets close to $\omega_{rl}$, and coupling constraints (Section 2.2 and its annex question).
- Docking simulation with $K_\infty$ (Section 2.3), as a MATLAB `lsim` simulation rather than a Simulink model.
- Annex question: closed-loop optimal command that ends at $X_1$.

**Not covered**
- The written answers and comments asked by the assignment (for example "comment" items on margins and on the Bode plot of $K_{LQG}$) are not part of this repository. The scripts only print the numbers needed to write them.
- The Q3.1 to Q3.5 derivations are written as comments and symbolic code, not as a separate written report.
- Docking with the LQG controller is not simulated, because the assignment only asks for $K_\infty$.
- Numerical results are not reproduced in this README: run the script to get them. The new parts (controllability, closed loop, revenue, $\rho$ search, template check, docking) were written after the project and have not been checked against the original course report.
