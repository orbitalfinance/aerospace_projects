# Spacecraft Rendezvous: Optimal Approach, LQG and H∞ Control

## Context

Design project (*Bureau d'Études*) for the course **Commande des systèmes** (control systems) at **ISAE-SUPAERO**, 2022. Written in MATLAB by Santo Mancuso.

A module M approaches a space station S on a circular orbit. The project first computes a minimum-energy open-loop rendezvous trajectory with optimal control theory. It then designs station-keeping controllers for the terminal phase, 10 m from the station: LQ, LQG, LQG/LTR and a structured H∞ controller.

## Objective

1. Write the relative dynamics in state-space form and check controllability with a single thrust direction.
2. Use Pontryagin's maximum principle to find the open-loop command that achieves rendezvous $X(T)=0$ at $T = T_{orb}/4$ with minimum energy. Find the largest initial distance that can be covered with an energy budget of 1.
3. Stabilise the module around $X_1 = [0,\,-10,\,0,\,0]^T$ and reject disturbances with LQ, LQG and LQG/LTR controllers, and compare their stability margins.
4. Synthesise a decoupled structured H∞ controller $K_\infty = \mathrm{diag}(K_z, K_x)$ against frequency templates, and analyse the margins and cross-couplings.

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

**LQ / LQG / LTR.**
- LQ state feedback with `lqr`, $Q = \mathrm{diag}(0.01, 0.01, 0, 0)$ and $R = I_2$.
- Kalman gain from the dual LQ problem, with input noise $W = 0.1\,BB^T$ and measurement noise $V = I_2$ (only $x$ and $z$ are measured).
- Loop transfer recovery by scaling the state noise $W = 0.1\rho\,BB^T$ until both phase margins exceed 45°. The script uses $\rho = 26$.
- Single-loop margins are computed by opening one channel while the other stays closed. The multivariable modulus margin is $1/\|(I+KG)^{-1}\|_\infty$.

**Structured H∞.** `tunableTF` controllers (relative degree 2: 1 zero, 3 poles, as in the assignment) are tuned with `systune`. The constraints are templates on the rejection functions $w_z\to z$ and $w_x\to x$, roll-off templates on $K_z$ and $K_x$, and, in a last step, gain limits on the cross-couplings.

## Folder structure

```
spacecraft-rendezvous-lqg/
├── README.md
├── src/
│   ├── rendezvous_main.m      Main script: optimal rendezvous (symbolic), LQ, LQG, LQG/LTR, H∞
│   ├── lqg_hinf_training.m    Practice runs (toy LQR, first LQG/H∞ settings)
│   └── lqg_siso_example.m     LQG warm-up on a 3-state SISO plant (uses data/problemeLQG.mat)
└── data/
    └── problemeLQG.mat        Provided by the course: G (ss), Kc (1x3), Kf (1x3)
```

## How to run

- MATLAB **R2021b or later**.
- Toolboxes: **Control System Toolbox** (`lqr`, `hinfnorm`, `tunableTF`, `systune`, `TuningGoal`, `viewGoal`) and **Symbolic Math Toolbox** (`rendezvous_main.m`, Part 1).

```matlab
run('src/rendezvous_main.m')     % main project (Part 1 is symbolic and takes a while)
run('src/lqg_siso_example.m')    % loads data/problemeLQG.mat automatically
run('src/lqg_hinf_training.m')   % standalone practice script
```

All three scripts are independent and start with `clear; close all; clc`.

## Key results

The scripts print or plot the following:
- **Controllability.** Only the tangential thrust $\varphi_x$ makes the system controllable, so it is the one used for the optimal approach.
- **Optimal approach.** The script plots the state, command and in-plane trajectories and prints the consumed energy for the initial conditions $x(0)=1000$ m, $x(0)=-1000$ m, $z(0)=1000$ m and $z(0)=-1000$ m. It also searches, in 20 m steps, for the maximum initial along-track distance $|x(0)|_{\max}$ that can be covered with an energy budget of 1.
- **LQ → LQG.** The script checks the separation principle: the LQG closed-loop poles are the union of the LQ and Kalman-filter poles. It prints the single-loop margins on the $x$ and $z$ channels and the multivariable modulus margin for comparison with the LQ state feedback.
- **LQG/LTR.** The state-noise scaling $\rho$ was increased until both phase margins exceeded 45°, which gave $\rho = 26$. The Bode plots of $K_{LQG}$ before and after LTR are overlaid.
- **H∞.** The script plots how well the tuned controller meets the templates (`viewGoal`) and prints its margins and cross-coupling peak gains. It then repeats the synthesis with $\omega_{perf} = 4$ rad/s, close to $\omega_{rl} = 5$ rad/s, to show that the trade-off becomes harder. A last synthesis adds gain constraints on $w_z\to x$ and $w_x\to z$ to reduce the cross-coupling.

## Files provided by the course

- `data/problemeLQG.mat`: plant and gains for the SISO LQG warm-up exercise.
- The assignment statement (not included) defines the model, the weights and the templates. The Part 1 trajectory/plot code appears to be based on a template distributed with the assignment.
- The docking part (Section 2.3) used Simulink models `simu_Docking_Hinf` and `simu_Docking_LQG`, which are **not available**. `rendezvous_main.m` skips that section with a warning when the models are missing.
