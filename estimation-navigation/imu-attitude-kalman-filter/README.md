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
│   ├── kalman3d_ekf_gyro_as_input.m     3D: quaternion, gyro as control input
│   └── kalman3d_ekf_gyro_bias.m         3D: quaternion + gyro bias estimation
├── lib/                                 lab framework (provided by the course)
├── data/                                simulated IMU data sets (.mat)
└── figures/                             screenshots of the results
```

## How to run

- MATLAB R2021b or later (it should also run on older versions from R2016b).
- **Aerospace Toolbox** for `angle2quat`, `angle2dcm`, `quat2angle` and `quat2dcm`.

Open one of the scripts in `src/` and press **Run**. The script adds `lib/` and `data/` to the path by itself. By default `useSimulation = true`:

1. The calibration (`runcalibration`) runs on `data/simimu_static.mat`.
2. The filter replays `data/simimu_2Dmaneuver.mat` (2D scripts) or `data/simimu_3Dmaneuver.mat` (3D scripts).
3. Figure 1 shows the estimated attitude (and the true attitude as a second box) together with the estimated and true yaw, pitch and roll angles.

The script stops at the end of the data set or when the figure is closed.

To use the real imu411 board (Windows only), set `useSimulation = false` and set `COM` to the board's serial port. The board must be lying flat and still during the calibration.

## Results

The screenshots were taken during the 2022 lab sessions, before the code clean-up described in the next section. In each plot, a dash-dot line is the estimate and a solid line is the true attitude from the simulation.

### 2D spirit level, accelerometer only

With the baseline tuning ($Q = 10^{-3}$, $R$ = calibrated accelerometer variance), the roll is tracked well during the large ±60° manoeuvre. Between 13 s and 16 s the IMU is shaken laterally. The accelerometer senses this inertial acceleration along $y$, and the filter takes it as a rotation, which gives spurious roll oscillations.

![Accelerometer-only roll filter, baseline tuning](figures/roll_accel_only_baseline.png)

The plots below show the effect of the tuning. A very small process noise ($Q=10^{-5}$) trusts the constant-angle model too much: the estimate is smooth but lags behind the true roll and underestimates the peaks. A larger $Q=10^{-2}$ tracks the manoeuvre closely but passes the lateral shaking straight into the estimate. Scaling the measurement noise ($R = 10^4\times$ `ACCVAR`) has an effect similar to lowering $Q$.

| $Q = 10^{-5}$ | $Q = 10^{-2}$ | $R = 10^4 \times$ `ACCVAR` |
|---|---|---|
| ![Q=1e-5](figures/roll_accel_only_Q_1e-5.png) | ![Q=1e-2](figures/roll_accel_only_Q_1e-2.png) | ![R x 1e4](figures/roll_accel_only_R_x1e4.png) |

With an accelerometer alone there is always a compromise between responsiveness and rejection of the inertial accelerations. This motivates adding the gyrometer.

### 2D spirit level with the gyrometer

| Tuning A | Tuning B |
|---|---|
| ![Roll with gyro, tuning A](figures/roll_with_gyro_tuning_a.png) | ![Roll with gyro, tuning B](figures/roll_with_gyro_tuning_b.png) |

These are two tunings of the 2D filter with the gyrometer. Fusing the gyro rate largely reduces the sensitivity to the lateral shaking at 13–16 s while keeping a good tracking of the manoeuvre. With tuning B the estimate follows the true roll almost exactly.

### 3D EKF

![3D EKF, Euler angles](figures/ekf3d_euler_angles.png)

This is an early run of the 3D EKF on the yaw/pitch/roll manoeuvre, with a tuning that relies mainly on the accelerometer. Roll and pitch follow the truth except during the shaking phase. Yaw is not observable from gravity alone, so it drifts and jumps. A correct use of the magnetometer is needed to estimate the heading.

## Code clean-up and fixes

The scripts were cleaned up for publication. The algorithms and the tuning values are the ones from the lab. The following bugs were fixed:

- **Measurement Jacobian $J_3$** (all 3D scripts): the factor 2 was missing in the code, although it appears in the derivation. The corrected Jacobian was checked numerically against finite differences.
- **Covariance update** (all 3D scripts): the code used `P = P - P*K*H`, which is not the Kalman update. It now uses `P = (I - K*H)*P`.
- **Prediction Jacobian** (7-state 3D filters): the covariance prediction now includes the quaternion–rate (or quaternion–bias) coupling block. Without this block the gyro bias could never be corrected by the measurements.
- **`kalman2d_roll_gyro_as_sensor.m`:** the measurement noise matrix was built as `diag([ra; rg])`, which does not match the order of the measurement vector $[g_x, a_y, a_z]$. The gyro variance was also given in (deg/s)² while the measurement is in rad/s. Both are now consistent.
- **General:** simulation mode is now the default; paths are relative to the script; the infinite loop stops at the end of the data or when the figure is closed; serial time-outs (NaN frames) are skipped before the prediction; and all comments are in English.

## Files provided by the course

The `lib/` folder and the data sets come from the lab package written by the ISAE teaching staff. They are kept so that the project runs on its own. They were only translated and fixed where needed to run.

| File | Role |
|---|---|
| `lib/imu411.m` | imu411 driver: open/read/close the serial link; simulation mode replays a `.mat` file with added sensor noise |
| `lib/@winserial/` | Windows serial-port class used by `imu411` (MEX `communicate.mexw64` + C source); only needed with the real hardware |
| `lib/runcalibration.m` | static calibration: sensor means (`ACC0`, `MAG0`, `GYR0`) and variances |
| `lib/launch3D.m`, `lib/update3D.m` | 3D box display and Euler-angle plots |
| `lib/quat2M.m` | quaternion to orientation matrix |
| `data/simimu_static.mat`, `data/simimu_2Dmaneuver.mat`, `data/simimu_3Dmaneuver.mat` | simulated IMU data with true attitude |
