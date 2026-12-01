# IMU Attitude Estimation with Kalman Filters

## Context

Lab for the Bayesian estimation course (F-SI301, Signal & Systems track, SISY) at ISAE-SUPAERO, 2022.
Done by Santo Mancuso with Vincenzo Cavalieri.

The lab uses the *imu411*, a small strapdown inertial unit built at ISAE around an STM32F411 board. It has a 3-axis gyrometer, a 3-axis accelerometer and a 3-axis magnetometer, all sampled at 100 Hz, plus a barometer and an ultrasonic range sensor. It talks to MATLAB through a serial port. A simulation mode replays recorded synthetic manoeuvres with additive Gaussian noise and also gives the true attitude, so the filters can be tuned and checked without the hardware.

![imu411 board](figures/imu411_board.png)

*The imu411 inertial unit and its body axes (picture from the lab statement).*

## Objective

The goal is to estimate the IMU attitude with Kalman filters, step by step:

1. **2D "spirit level":** estimate the roll angle $\theta_x$ from the accelerometer only, then add the x-gyrometer.
2. **3D attitude:** estimate the full attitude quaternion with an Extended Kalman Filter (EKF) using the accelerometer, magnetometer and gyrometer. The gyrometer is used either as an extra *sensor* or as a *control input*.
3. **Discussion extension:** estimate the gyrometer bias together with the attitude.

## Method

### Notation

- $\mathbf d$ is one IMU frame: gyro $g_{x,y,z}$ in deg/s, accelerometer $a_{x,y,z}$ in g, magnetometer $m_{x,y,z}$ in gauss.
- $\mathrm{ACC0}$ and $\mathrm{MAG0}$ are the gravity and magnetic field vectors measured in the reference frame during a static calibration (`runcalibration.m`). The same calibration gives the sensor noise variances `ACCVAR`, `MAGVAR` and `GYRVAR`.
- Every filter uses the standard EKF recursion, with sample time $\Delta t = 0.01$ s:

$$
\begin{aligned}
\text{predict:}\quad & \hat x_{k|k-1} = f(\hat x_{k-1}, u_k), && P_{k|k-1} = F_k P_{k-1} F_k^\top + Q\\
\text{update:}\quad & S_k = H_k P_{k|k-1} H_k^\top + R, && K_k = P_{k|k-1} H_k^\top S_k^{-1}\\
& \hat x_k = \hat x_{k|k-1} + K_k\big(y_k - h(\hat x_{k|k-1})\big), && P_k = (I - K_k H_k)\,P_{k|k-1}
\end{aligned}
$$

  Here $F_k = \partial f/\partial x$ and $H_k = \partial h/\partial x$ are evaluated at the current estimate.

### 2D roll filters

| Script | State | Prediction | Measurement $y$ | $h(x)$ |
|---|---|---|---|---|
| `kalman2d_roll_accel_only.m` | $\theta_x$ | $\theta_{k+1}=\theta_k$ | $[a_y, a_z]$ | $[\sin\theta,\ \cos\theta]$ |
| `kalman2d_roll_gyro_as_sensor.m` | $[\theta_x,\ \dot\theta_x]$ | $\begin{bmatrix}1&\Delta t\\0&1\end{bmatrix}x_k$ | $[g_x, a_y, a_z]$ | $[\dot\theta,\ \sin\theta,\ \cos\theta]$ |
| `kalman2d_roll_gyro_as_input.m` | $\theta_x$ | $\theta_{k+1}=\theta_k+\Delta t\, g_x$ | $[a_y, a_z]$ | $[\sin\theta,\ \cos\theta]$ |

For the accelerometer the Jacobian is $H = [\cos\theta,\ -\sin\theta]^\top$.

### 3D quaternion EKF

The attitude is the quaternion $q=[q_0,q_1,q_2,q_3]^\top$, with orientation matrix $M(q)$ (`quat2M.m`). The quaternion follows the kinematics

$$
\dot q = \tfrac12\,\Omega(\omega)\,q,\qquad
\Omega(\omega)=\begin{bmatrix}0&-p&-q&-r\\ p&0&r&-q\\ q&-r&0&p\\ r&q&-p&0\end{bmatrix},
$$

which is discretised as $q_{k+1} = (I + \tfrac{\Delta t}{2}\Omega(\omega_k))\,q_k$.

The accelerometer and magnetometer measure the reference vectors in the body frame:

$$
\begin{bmatrix}a_x\\a_y\\a_z\end{bmatrix} = M^\top\,\mathrm{ACC0} + w_a,\qquad
\begin{bmatrix}m_x\\m_y\\m_z\end{bmatrix} = M^\top\,\mathrm{MAG0} + w_m .
$$

The inertial (non-gravity) acceleration is treated as part of the noise $w_a$.

The measurement Jacobian is $H_{acc} = J_1\,\mathrm{ACC0}_1 + J_2\,\mathrm{ACC0}_2 + J_3\,\mathrm{ACC0}_3$, and $H_{mag}$ is built the same way from $\mathrm{MAG0}$. Here $J_i = \partial(\text{row } i \text{ of } M)^\top/\partial q$:

$$
J_1 = 2\begin{bmatrix}q_0&q_1&-q_2&-q_3\\-q_3&q_2&q_1&-q_0\\q_2&q_3&q_0&q_1\end{bmatrix},\quad
J_2 = 2\begin{bmatrix}q_3&q_2&q_1&q_0\\q_0&-q_1&q_2&-q_3\\-q_1&-q_0&q_3&q_2\end{bmatrix},\quad
J_3 = 2\begin{bmatrix}-q_2&q_3&-q_0&q_1\\q_1&q_0&q_3&q_2\\q_0&-q_1&-q_2&q_3\end{bmatrix}.
$$

| Script | State | Gyrometer | Measurement $y$ |
|---|---|---|---|
| `kalman3d_ekf_gyro_as_input.m` with `USE_GYRO = false` (basic EKF, course template) | $q$ (4) | not used, $q_{k+1} = q_k$ (random walk) | $[a;\ m]$ (6) |
| `kalman3d_ekf_gyro_as_sensor.m` | $[q;\ p,q,r]$ (7) | measured, $h = [M^\top\mathrm{ACC0};\ M^\top\mathrm{MAG0};\ p,q,r]$ | $[a;\ m;\ g]$ (9) |
| `kalman3d_ekf_gyro_as_input.m` | $q$ (4) | drives the prediction, $\omega = g$ | $[a;\ m]$ (6) |
| `kalman3d_ekf_gyro_bias.m` | $[q;\ b_x,b_y,b_z]$ (7) | drives the prediction, $\omega = g - b$, with a random-walk bias | $[a;\ m]$ (6) |

In the 7-state filters, the prediction Jacobian has a coupling block between the quaternion and the rates (or biases), with $\Omega(\omega)\,q = \Xi(q)\,\omega$:

$$
\frac{\partial q_{k+1}}{\partial \omega} = \frac{\Delta t}{2}\,\Xi(q),\qquad
\Xi(q) = \begin{bmatrix}-q_1&-q_2&-q_3\\ q_0&-q_3&q_2\\ q_3&q_0&-q_1\\ -q_2&q_1&q_0\end{bmatrix}.
$$

For the bias filter, the coupling block is $-\Xi(q)\,\Delta t/2$. It is the only path through which the accelerometer and magnetometer innovations can correct the bias.

After each update the quaternion is renormalised.

## Folder structure

```
imu-attitude-kalman-filter/
├── src/                                 main scripts (run one of them)
│   ├── kalman2d_roll_accel_only.m       2D: roll from accelerometer only
│   ├── kalman2d_roll_gyro_as_sensor.m   2D: roll + roll rate, gyro as a measurement
│   ├── kalman2d_roll_gyro_as_input.m    2D: roll, gyro integrated in the prediction
│   ├── kalman3d_ekf_gyro_as_sensor.m    3D: quaternion + body rates, gyro as a measurement
│   ├── kalman3d_ekf_gyro_as_input.m     3D: quaternion, gyro as control input (USE_GYRO = false: basic EKF)
│   ├── kalman3d_ekf_gyro_bias.m         3D: quaternion + gyro bias estimation (optional artificial bias)
│   └── run_all_filters.m                runs every filter, prints the RMSE tables, draws the comparison figures
├── lib/                                 lab framework (provided by the course) + project helpers
├── data/                                simulated IMU data sets (.mat)
└── figures/                             figures of the README (produced by the scripts)
```

## How to run

- MATLAB R2021b or later (tested with R2026b).
- **Aerospace Toolbox** for `angle2quat`, `angle2dcm`, `quat2angle` and `quat2dcm`.

Open one of the filter scripts in `src/` and press **Run**. The script adds `lib/` and `data/` to the path by itself. By default `useSimulation = true`:

1. The calibration (`runcalibration`) runs on `data/simimu_static.mat`.
2. The filter replays `data/simimu_2Dmaneuver.mat` (2D scripts) or `data/simimu_3Dmaneuver.mat` (3D scripts).
3. Figure 1 shows the estimated attitude (and the true attitude as a second box) together with the estimated and true yaw, pitch and roll angles, live.
4. At the end the script prints the RMSE of the estimated angles with respect to the truth (roll for the 2D scripts; yaw, pitch, roll and the total attitude error angle $2\arccos|\hat q^\top q|$ for the 3D scripts) and opens a figure with the estimate vs. the truth and the error over time (`lib/attitude_error_report.m`). `kalman3d_ekf_gyro_bias.m` also plots the estimated gyro biases.

Switches at the top of every script (they can also be set from outside through a struct `RUN_OPTIONS`, see `run_all_filters.m`):

| Setting | Default | Role |
|---|---|---|
| `SHOW_ANIMATION` | `true` | live 3D box and Euler-angle plots (figure 1). Forced to `false` when MATLAB runs without the desktop (`matlab -batch`), so the scripts run headless. |
| `SAVE_FIGURES` | `false` | write the result figures as PNG (110 dpi) to `figures/` |
| `SEED` | `1` | seed of the simulated sensor noise, so that the numbers below are reproducible |
| tuning (`qa`, `qw`, `qb`, `ra`, `raScale`, `rgScale`) | see each script | process and measurement noise values |
| `USE_GYRO` (3D gyro-as-input script) | `true` | `false` runs the basic 3D EKF of the course template (accelerometer + magnetometer only) |
| `ADDED_GYRO_BIAS` (bias script) | `[0 0 0]` | constant offset [deg/s] added to the simulated gyro readings after the calibration |

`run_all_filters` (or `run_all_filters(true)` to also rewrite `figures/`) runs the 19 cases used in this README without animation and prints all the tables below. It takes about 70 to 90 s; a single filter script takes about 5 to 20 s headless (MATLAB start-up excluded).

To use the real imu411 board (Windows only), set `useSimulation = false` and set `COM` to the board's serial port. The board must be lying flat and still during the calibration.

## Results

All numbers come from `run_all_filters` (seed 1). Both manoeuvres last 20 s (2002 samples at 100 Hz). They contain large rotations (up to 243 deg/s) during the first 13 s, then a **lateral shaking phase** in which the IMU is translated back and forth: the accelerometer norm differs from 1 g only there, from 13.07 s to 16.58 s (2D) and from 13.05 s to 16.66 s (3D), with inertial accelerations up to 0.27 g (2D) and 0.29 g (3D). The RMSE is therefore given over the whole run, over the **rotation phase** (1 s to the start of the shaking) and over the **shaking phase**. For the 2D filters the error is the roll error; for the 3D filters it is the total attitude error angle.

### 1. Basic spirit level: roll from the accelerometer only

**State space model.** The state is the roll angle, $x = \theta_x$. With no information on the motion, the angle is modelled as a random walk; the accelerometer measures gravity (1 g) in the body $y$ and $z$ axes:

$$
\theta_{k+1} = \theta_k + w_k,\quad w_k \sim \mathcal N(0, Q);\qquad
y_k = \begin{bmatrix}a_y\\a_z\end{bmatrix} = \begin{bmatrix}\sin\theta_k\\ \cos\theta_k\end{bmatrix} + v_k,\quad v_k \sim \mathcal N(0, R).
$$

**Jacobians.** $F = \partial f/\partial\theta = 1$ and $H = \partial h/\partial\theta = [\cos\theta,\ -\sin\theta]^\top$, evaluated at the predicted estimate. $R = \mathrm{diag}(\mathrm{ACCVAR}_y, \mathrm{ACCVAR}_z)$ comes from the calibration (about $3\times10^{-5}\ g^2$).

**Test.** The EKF is coded in `kalman2d_roll_accel_only.m` and runs in real time on the board or on the simulated 2D manoeuvre.

**Effect of Q and R.** Four tunings, from the lab sessions:

| Tuning | $Q/R$ | RMSE all [deg] | rotation [deg] | shaking [deg] |
|---|---|---|---|---|
| baseline: $Q = 10^{-3}$, $R$ = `ACCVAR` | 24 | 6.795 | 0.361 | 16.186 |
| $Q = 10^{-5}$, $R$ = `ACCVAR` | 0.24 | 6.706 | 0.914 | 15.900 |
| $Q = 10^{-2}$, $R$ = `ACCVAR` | 240 | 6.796 | 0.367 | 16.188 |
| $Q = 10^{-3}$, $R = 10^4\times$ `ACCVAR` | 0.0024 | 7.239 | 8.346 | 7.686 |

![Accelerometer-only roll filter, four tunings](figures/roll_accel_only_tunings.png)

*Accelerometer-only roll filter. Top: true roll and the four estimates. Bottom: roll error; the dotted lines bound the lateral shaking phase.*

- For this scalar filter only the ratio $Q/R$ matters (the gain depends on $P/R$, and $P$ scales with $Q$).
- With $Q/R \gg 1$ (baseline and $Q=10^{-2}$) the gain is close to 1: the filter simply inverts the accelerometer at every sample. The two runs give the same RMSE (6.795 and 6.796 deg). The rotations are followed (0.36 deg) but the lateral shaking goes straight into the estimate (16.2 deg RMSE, up to about 40 deg of error).
- A small $Q$ means trusting the constant-angle model more: with $Q/R = 0.24$ the estimate starts to lag behind the fast rotations (0.91 deg in the rotation phase) and the shaking is barely reduced. With $Q/R = 0.0024$ ($R \times 10^4$) the shaking error is halved (7.7 deg) but the lag during the 60 deg roll manoeuvre gives 8.3 deg of RMSE (errors of about 25 deg around 10-12 s).
- No tuning is good in both phases: the accelerometer cannot distinguish an inertial acceleration from a tilt. This is the compromise that motivates the gyrometer.

### 2. Enhanced spirit level: adding the x-gyrometer

**Gyro as a sensor** (`kalman2d_roll_gyro_as_sensor.m`): state $x = [\theta_x,\ \dot\theta_x]^\top$, constant-rate model and gyro measurement:

$$
x_{k+1} = \begin{bmatrix}1&\Delta t\\0&1\end{bmatrix}x_k + w_k,\qquad
y_k = \begin{bmatrix}g_x\\a_y\\a_z\end{bmatrix} = \begin{bmatrix}\dot\theta_k\\ \sin\theta_k\\ \cos\theta_k\end{bmatrix} + v_k,\qquad
H = \begin{bmatrix}0&1\\ \cos\theta&0\\ -\sin\theta&0\end{bmatrix}.
$$

**Gyro as a control input** (`kalman2d_roll_gyro_as_input.m`): state $x = \theta_x$, the gyro drives the prediction, $\theta_{k+1} = \theta_k + \Delta t\, g_x + w_k$ ($F = 1$), and the measurement is the accelerometer as in section 1.

| Filter | Tuning | RMSE all [deg] | rotation [deg] | shaking [deg] |
|---|---|---|---|---|
| accelerometer only | baseline | 6.795 | 0.361 | 16.186 |
| gyro as sensor | lab: $Q = \mathrm{diag}(10^{-3}, 10^{-3})$, $R_a = 10^4\,$`ACCVAR`, $R_g = 0.1\,$`GYRVAR` | 3.230 | 0.229 | 7.686 |
| gyro as sensor | current: $Q = \mathrm{diag}(10^{-8}, 10^{-2})$, $R_a = 10^3\,$`ACCVAR`, $R_g$ = `GYRVAR` | **0.260** | 0.324 | **0.137** |
| gyro as input | lab: $Q = 10^{-4}$, $R_a = 100\,$`ACCVAR` | 5.820 | 0.148 | 13.873 |
| gyro as input | current: $Q = 10^{-8}$, $R_a = 10^3\,$`ACCVAR` | **0.258** | 0.321 | **0.137** |

![2D roll filters](figures/roll_2d_comparison.png)

*Top: roll error of the three 2D filters with the current tuning. Bottom: filters with the gyrometer, lab tuning (dashed) vs. current tuning (solid).*

- **Tuning.** With the lab values, the process noise on the angle ($10^{-3}$ or $10^{-4}$ rad² per step, i.e. 1.8 or 0.6 deg of standard deviation per sample) is far larger than the real uncertainty of a gyro-driven prediction, so the accelerometer still dominated and the shaking still appeared (7.7 and 13.9 deg RMSE in the shaking phase). The current tuning follows the physics: the gyro noise integrated over one step is $\Delta t^2\,\mathrm{GYRVAR} \approx 10^{-9}$ rad², so $Q_\theta = 10^{-8}$ (margin of 10); the accelerometer noise includes the expected inertial acceleration, $R_a = 10^3\times$`ACCVAR` $\approx 0.03\ g^2$ (0.17 g std); for the sensor version, the rate random walk $Q_{\dot\theta} = 10^{-2}$ (rad/s)² is not critical (0.1, 1 and 10 gave identical results in the tuning sweep) because the gyro measurement drives the rate state.
- **Improvement.** The gyrometer reduces the whole-run RMSE from 6.8 deg to 0.26 deg and the shaking-phase RMSE from 16.2 to 0.14 deg: the angle now comes from the integrated rate, and the accelerometer only slowly corrects the drift. The price is a slightly larger error during the fast rotations (0.32 deg instead of 0.15 to 0.23 deg with the lab tuning), since the accelerometer corrections are now slow and the small errors of the discrete integration at rates up to 243 deg/s are not removed immediately.
- **Sensor vs. input.** Once tuned consistently, both give the same accuracy (0.260 and 0.258 deg). The input version is simpler (1 state, no model of the angular acceleration, no $Q$ on the rate) and is the usual strapdown choice. The sensor version costs one more state and needs a rate dynamics model, but it gives a filtered rate estimate and can keep predicting through a missing or saturated gyro sample.

### 3. Basic EKF for 3D estimation (accelerometer + magnetometer)

The course template (run here as `kalman3d_ekf_gyro_as_input.m` with `USE_GYRO = false`) estimates the quaternion with a random-walk model, $q_{k+1} = q_k + w_k$ ($F = I_4$), and the 6 measurements $[a;\ m] = [M^\top\mathrm{ACC0};\ M^\top\mathrm{MAG0}] + v$, with the Jacobians $H_{acc}$, $H_{mag}$ given in [Method](#3d-quaternion-ekf).

| Tuning | RMSE yaw / pitch / roll [deg] | total angle: all / rotation / shaking [deg] |
|---|---|---|
| lab: $Q = 10^{-4} I_4$, $R_a = 10^{-4}$ | 11.726 / 5.821 / 5.093 | 14.080 / 0.607 / 33.086 |
| current: $Q = 10^{-4} I_4$, $R_a = 10^{-3}$ | 10.968 / 5.498 / 4.890 | 13.269 / 1.314 / 31.104 |

![Basic 3D EKF](figures/ekf3d_basic_error.png)

*Basic 3D EKF (no gyrometer), current tuning: estimated vs. true Euler angles, errors and total attitude error angle.*

With the magnetometer the heading is observable, so all three angles follow the slow motions. Without a dynamic model, the filter has the same limitation as the 2D accelerometer-only spirit level, in 3D: during the shaking phase the inertial acceleration is read as a tilt and the total attitude error reaches several tens of degrees (31 deg RMSE). The yaw error is also large there because the wrong tilt is propagated to the heading through the magnetometer (the magnetic field has a large vertical component). Among the tested values, increasing $R_a$ from $10^{-4}$ to $10^{-3}$ is a small improvement (14.1 to 13.3 deg) that costs lag in the rotation phase (0.61 to 1.31 deg).

### 4. Gyrometer as a new sensor (7 states)

`kalman3d_ekf_gyro_as_sensor.m`: the template is adapted as asked in the lab statement.

- **Sizes:** state $X = [q_0, q_1, q_2, q_3, p, q, r]^\top$ (7), measurement $y = [a_x, a_y, a_z, m_x, m_y, m_z, g_x, g_y, g_z]^\top$ (9), $P$ and $Q$ are 7x7, $R$ is 9x9 (calibrated `MAGVAR` and `GYRVAR` converted to (rad/s)²).
- **Prediction** (equation 9): $q_{k+1} = (I + \tfrac{\Delta t}{2}\Omega(p,q,r))\,q_k$, rates constant (random walk). The covariance uses the full Jacobian, with the block $\partial q_{k+1}/\partial(p,q,r) = \tfrac{\Delta t}{2}\Xi(q)$.
- **Update:** $h(X) = [M^\top\mathrm{ACC0};\ M^\top\mathrm{MAG0};\ p;\ q;\ r]$, $H = \begin{bmatrix}H_{acc} & 0\\ H_{mag} & 0\\ 0 & I_3\end{bmatrix}$, then the quaternion is renormalised.

| Tuning | RMSE yaw / pitch / roll [deg] | total angle: all / rotation / shaking [deg] |
|---|---|---|
| lab: $Q = 10^{-4} I_7$, $R_a = 10^{-6}$ | 12.810 / 7.074 / 6.224 | 15.842 / 0.716 / 37.222 |
| current: $Q = \mathrm{diag}(10^{-8} I_4, 10^{-2} I_3)$, $R_a = 10^{-2}$ | **0.235 / 0.167 / 0.194** | **0.346** / 0.388 / 0.391 |

| Lab tuning | Current tuning |
|---|---|
| ![Gyro as sensor, lab tuning](figures/kalman3d_ekf_gyro_as_sensor_lab_error.png) | ![Gyro as sensor, current tuning](figures/kalman3d_ekf_gyro_as_sensor_error.png) |

*3D EKF with the gyro as a sensor. Left: lab tuning, the lateral shaking is taken as a rotation (errors up to about 90 deg). Right: current tuning (note the scale: errors below 1 deg).*

The lab tuning was clearly bad: $R_a = 10^{-6}\ g^2$ is 30 times *smaller* than the calibrated accelerometer noise and ignores the inertial acceleration, while $Q = 10^{-4}$ on the quaternion lets it jump freely; the filter was then even worse than the basic EKF (15.8 deg). With a small quaternion process noise (the quaternion is propagated by the rate states), a random walk on the rates and an accelerometer noise that includes 0.1 g of inertial acceleration, the error drops to 0.35 deg, and the shaking is rejected (0.39 deg RMSE in that phase). The remaining errors (peaks of about 1 deg) appear during the fast rotations; changing $Q_\omega$ from $10^{-2}$ to 1 does not change the result (sweep done during the tuning).

### 5. Gyrometer as a control input (4 states)

`kalman3d_ekf_gyro_as_input.m`: state $q$ (4), measurement $[a;\ m]$ (6), and the prediction uses the measured rates, $q_{k+1} = (I + \tfrac{\Delta t}{2}\Omega(g_k))\,q_k$, so $F_k = I + \tfrac{\Delta t}{2}\Omega(g_k)$.

| Tuning | RMSE yaw / pitch / roll [deg] | total angle: all / rotation / shaking [deg] |
|---|---|---|
| lab: $Q = 10^{-4} I_4$, $R_a = 10^{-4}$ | 11.720 / 5.817 / 5.093 | 14.074 / 0.526 / 33.077 |
| current: $Q = 10^{-8} I_4$, $R_a = 10^{-2}$ | **0.218 / 0.174 / 0.194** | **0.339** / 0.394 / 0.330 |

![Gyro as input](figures/kalman3d_ekf_gyro_as_input_error.png)

*3D EKF with the gyro as a control input, current tuning.*

Same conclusion as in 2D: with the lab tuning the accelerometer dominates (same result as the basic EKF, 14.07 vs. 14.08 deg); with the current tuning the gyro carries the attitude and the result equals the 7-state filter (0.339 vs. 0.346 deg) with 4 states instead of 7 and a 6x6 instead of 9x9 innovation matrix.

### 6. Comparison of all filters

RMSE over the whole run [deg] (2D: roll; 3D: total attitude error angle), with the rotation-phase and shaking-phase values for the current tuning:

| Filter | Script | Lab tuning | Current tuning | rotation | shaking |
|---|---|---|---|---|---|
| 2D accelerometer only | `kalman2d_roll_accel_only.m` | 6.795 | 6.795 (unchanged) | 0.361 | 16.186 |
| 2D gyro as sensor | `kalman2d_roll_gyro_as_sensor.m` | 3.230 | 0.260 | 0.324 | 0.137 |
| 2D gyro as input | `kalman2d_roll_gyro_as_input.m` | 5.820 | 0.258 | 0.321 | 0.137 |
| 3D basic (acc + mag) | `kalman3d_ekf_gyro_as_input.m`, `USE_GYRO = false` | 14.080 | 13.269 | 1.314 | 31.104 |
| 3D gyro as sensor (7 states) | `kalman3d_ekf_gyro_as_sensor.m` | 15.842 | 0.346 | 0.388 | 0.391 |
| 3D gyro as input (4 states) | `kalman3d_ekf_gyro_as_input.m` | 14.074 | 0.339 | 0.394 | 0.330 |
| 3D gyro bias (7 states) | `kalman3d_ekf_gyro_bias.m` | 13.988 | 0.437 | 0.447 | 0.613 |

![RMSE comparison](figures/rmse_comparison.png)

*Whole-run RMSE of every filter, lab tuning vs. current tuning (log scale).*

![3D filters, attitude error over time](figures/attitude_3d_comparison.png)

*Total attitude error angle of the 3D filters over time (log scale), lab tuning (top) and current tuning (bottom). The dotted lines bound the lateral shaking phase.*

- Without the gyrometer (2D accelerometer only, 3D basic) the error is dominated by the lateral shaking, whatever the tuning.
- With the gyrometer, the error drops by a factor of about 25 (2D) and 40 (3D), provided the noise values describe the real uncertainties. With the lab tuning, all the 3D filters behave like the basic EKF (14 to 16 deg).
- The bias filter is slightly less accurate (0.44 deg) than the gyro-as-input filter on these bias-free data: the three extra states must be estimated from the same measurements, and they absorb part of the attitude errors of the shaking phase (0.61 vs. 0.33 deg in that phase). This is the price of robustness to a real bias (section 7).

### 7. Gyrometer bias estimation

`kalman3d_ekf_gyro_bias.m` is the gyro-as-input filter with the state augmented by the three gyro biases (random walk), as described in [Non-constant gyrometer bias](#non-constant-gyrometer-bias). The simulated data contain **no gyro bias** (in `simimu_static.mat` the gyro channels are exactly zero, and in the manoeuvre files they are the true body rates, `xtrue` rows 5:7; `imu411` only adds zero-mean white noise). On these data the final bias estimate is $[-0.0030, +0.0206, -0.0055]$ deg/s with the current tuning ($q_b = 10^{-6}$ (deg/s)² per step). With the lab value $q_b = 10^{-3}$ the bias states moved by several deg/s during the shaking phase and ended at $[-0.0763, +0.1733, +0.0409]$ deg/s.

**Bias test.** With `ADDED_GYRO_BIAS = [1 -1 0.5]` deg/s, a constant offset is added to the simulated gyro readings after the calibration (as a turn-on or temperature drift would do; the bias state starts from the calibration mean `GYR0`, close to zero):

| | value |
|---|---|
| true added bias [deg/s] | +1.0000, -1.0000, +0.5000 |
| final estimate [deg/s] | +0.9970, -0.9793, +0.4946 |
| time after which the estimate stays within 0.1 deg/s of the truth | x: 11.80 s, y: 8.71 s, z: 6.52 s |
| total attitude error angle RMSE (all / rotation / shaking) | 0.437 / 0.448 / 0.614 deg |
| same data, bias states frozen ($q_b = 0$, $P_{b,0} = 0$) | 1.733 / 1.276 / 2.240 deg |

![Gyro bias estimate](figures/gyro_bias_test_bias.png)

*Estimated gyro biases (solid) and true added bias (dashed). The first samples (large initial bias covariance) are clipped by the zoom.*

![Gyro bias test, attitude error](figures/gyro_bias_test_error.png)

*Attitude error of the bias filter with the added bias.*

The biases converge within about 1 s to the right order of magnitude and settle within 0.1 deg/s after 6.5 to 11.8 s. The attitude accuracy with the added bias is the same as without bias (0.437 deg), whereas ignoring the bias multiplies the error by 4 (1.733 deg). The $x$ and $y$ biases are observed through the tilt drift seen by the accelerometer and the $z$ bias mainly through the heading drift seen by the magnetometer.

## Code clean-up and fixes

The scripts were cleaned up for publication; the filter models are the ones of the lab. The following changes were made:

- **Measurement Jacobian $J_3$** (all 3D scripts): the factor 2 was missing in the code, although it appears in the derivation. The corrected Jacobian was checked numerically against finite differences.
- **Covariance update** (all 3D scripts): the code used `P = P - P*K*H`, which is not the Kalman update. It now uses `P = (I - K*H)*P`.
- **Prediction Jacobian** (7-state 3D filters): the covariance prediction now includes the quaternion-rate (or quaternion-bias) coupling block. Without this block the gyro bias could never be corrected by the measurements.
- **`kalman2d_roll_gyro_as_sensor.m`:** the measurement noise matrix was built as `diag([ra; rg])`, which does not match the order of the measurement vector $[g_x, a_y, a_z]$. The gyro variance was also given in (deg/s)² while the measurement is in rad/s. Both are now consistent.
- **Tuning** of the filters that use the gyrometer (sections 2 to 7): the lab values are kept in the comments of each script and in `run_all_filters.m`, which reruns them for comparison. The accelerometer-only filter keeps its lab tuning.
- **Headless runs and outputs:** the live animation can be turned off (`SHOW_ANIMATION`, automatically off without the desktop), figures can be exported (`SAVE_FIGURES`), the noise seed is fixed, and `run_all_filters.m` reproduces every number of this README.
- **General:** simulation mode is the default; paths are relative to the script; the loop stops at the end of the data or when the figure is closed; serial time-outs (NaN frames) are skipped before the prediction; and all comments are in English.

## Discussion

Answers to the discussion questions of the lab statement.

### Constant acceleration (coordinated turn)

**Is the EKF adapted?** No. The accelerometer measures the specific force $f = a - g$, expressed in the body frame. The filters assume $f \approx -g$, i.e. the inertial acceleration is a zero-mean, white perturbation inside $w_a$. The shaking phase of the simulation already shows what a non-gravity acceleration does: 16 deg of roll RMSE for the accelerometer-only filter and 31 deg of attitude RMSE for the basic 3D EKF. Even this shaking is zero-mean over time, which is why the gyro-based filters with a large $R_a$ can reject it (0.33 to 0.39 deg). In a coordinated turn the centripetal acceleration $\omega \times v$ is **constant and not zero-mean**, and the specific force stays aligned with the body $z$ axis. The accelerometer then "sees" the apparent vertical, not the true one: the filter converges to a wings-level attitude (bank angle pulled towards zero) while the aircraft is banked. The error is a bias, not noise, so it is not averaged out; a smaller $R_a$ only makes it converge faster to the wrong answer. With a large $R_a$ the gyro integration carries the attitude for a while, but on a long turn the slow accelerometer correction still pulls the bank angle towards zero.

**Possible improvements:**

- **Adaptive $R$ / gating:** inflate $R_{acc}$ (or skip the accelerometer update) when $\big|\,\|a\| - 1\,g\big|$ exceeds a threshold or when the turn rate is large. Simple, but in a coordinated turn $\|a\| = 1/\cos\phi$ stays close to $1\,g$ for moderate bank angles, so the norm test alone misses the turn: the gate should also use the gyro rates (sustained yaw rate).
- **Compensate the known acceleration:** with a velocity source (airspeed, GNSS), predict the specific force as $M^\top \mathrm{ACC0} + \omega \times v_b$ (plus $\dot v_b$ if available) in $h(x)$, so the accelerometer innovation only contains the gravity direction error.
- **Extend the state:** estimate velocity (and position) with a GNSS/INS filter; attitude then becomes observable through the velocity errors instead of a direct gravity measurement.
- **Rely more on the gyro during manoeuvres:** gyro as control input with a bias state (as in `kalman3d_ekf_gyro_bias.m`), and the magnetometer (or GNSS track) for heading.

### Adapting the filter to a specific use

- **Handheld device:** motions are short and random, with near-zero mean acceleration. A random-walk rate model with a fairly large $Q$ and accelerometer gating on $\|a\| \approx 1\,g$ works well. Indoor magnetic disturbances are common: gate the magnetometer on $\|m\|$ and on the dip angle, or use it for yaw only.
- **Car:** mostly planar motion, small roll and pitch, yaw rate linked to speed and steering. Use vehicle constraints (no lateral or vertical velocity in the body frame), the odometer / wheel speeds to compensate the centripetal and longitudinal accelerations, and GNSS for heading. The magnetometer is strongly disturbed by the vehicle body and often left out.
- **Quadrotor:** high dynamics and strong motor vibrations. Low-pass or notch filtering of the accelerometer, a larger $R_{acc}$, gyro as control input at high rate, estimation of the gyro biases, and a drag model (body horizontal accelerations proportional to velocity) for better tilt estimation. Barometer, GNSS or optical flow add altitude and velocity.

In all cases the tuning follows the application, as in sections 2 to 5: $Q$ from the real uncertainty of the prediction (gyro noise, expected angular dynamics), $R$ from the calibrated sensor variance plus the expected disturbances (inertial accelerations, vibrations, magnetic perturbations), and consistency checks on the innovations (chi-square gating with $\nu^\top S^{-1} \nu$).

### Non-constant gyrometer bias

The bias is added to the state and modelled as a random walk, $b_{k+1} = b_k + w_b$, with $w_b \sim \mathcal N(0, Q_b)$. $Q_b$ sets how fast the bias may drift (it can be derived from the bias instability / rate random walk of the gyro datasheet). The prediction uses the corrected rate $\omega = g - b$, and the bias is corrected only through the coupling block $-\tfrac{\Delta t}{2}\Xi(q)$ of the prediction Jacobian, i.e. through the accelerometer and magnetometer innovations. This is what `kalman3d_ekf_gyro_bias.m` implements; section 7 shows it recovering a constant 1 deg/s bias to within 0.03 deg/s. A first-order Gauss-Markov model, $b_{k+1} = e^{-\Delta t/\tau} b_k + w_b$, is an alternative when the bias is known to stay bounded. The rotation around the gravity axis is only observable through the magnetometer, so the bias on that axis converges only when the magnetometer is used.

### Order of the prediction step

In the 7-state filters, the prediction Jacobian `Fjac` (and the coupling block $\Xi(q)$) is computed from the state **before** it is propagated, and only then `X = F*X` is applied. This is the correct EKF linearisation: $F_k = \partial f/\partial x$ must be evaluated at $\hat x_{k-1|k-1}$, the point around which $f$ is linearised to propagate the covariance. Evaluating it after the state update would use $\hat x_{k|k-1}$, which adds a one-step linearisation error (small at 100 Hz, but systematic).

## Scope

Covered: every question of the lab statement, in simulation (2D spirit level with and without the gyrometer, basic 3D EKF, 3D EKF with the gyro as a sensor and as a control input, discussion questions), plus gyro bias estimation tested with an artificial bias. All scripts run headless; every number and figure above is produced by the current code.

Not covered:

- Runs on the real imu411 hardware (Windows serial driver and board needed). On real data the sensor noise is not white, the gyro has a real bias and the magnetometer is disturbed, so the tuning would have to be checked again.
- The improvements proposed in the discussion (adaptive $R$, acceleration compensation, application-specific models) are not implemented.
- The tuning was chosen from a small grid of values on one simulated manoeuvre and one noise seed; no systematic optimisation or Monte Carlo study was done.

## Files provided by the course

The `lib/` folder and the data sets come from the lab package written by the ISAE teaching staff. They are kept so that the project runs on its own. They were only translated and fixed where needed to run. `launch3D.m` and `update3D.m` are called only when the live animation is on.

| File | Role |
|---|---|
| `lib/imu411.m` | imu411 driver: open/read/close the serial link; simulation mode replays a `.mat` file with added sensor noise |
| `lib/@winserial/` | Windows serial-port class used by `imu411` (MEX `communicate.mexw64` + C source); only needed with the real hardware |
| `lib/runcalibration.m` | static calibration: sensor means (`ACC0`, `MAG0`, `GYR0`) and variances |
| `lib/launch3D.m`, `lib/update3D.m` | 3D box display and Euler-angle plots |
| `lib/quat2M.m` | quaternion to orientation matrix |
| `lib/attitude_error_report.m` | project helper (not from the course): RMSE and error plots against the simulated truth |
| `lib/run_option.m`, `lib/save_figure.m` | project helpers (not from the course): optional run settings (`RUN_OPTIONS`) and PNG export |
| `data/simimu_static.mat`, `data/simimu_2Dmaneuver.mat`, `data/simimu_3Dmaneuver.mat` | simulated IMU data with true attitude |
