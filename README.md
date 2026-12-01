# Aerospace Projects: MATLAB / Simulink

Engineering projects I carried out in **MATLAB and Simulink** during my studies at **ISAE-SUPAERO** (Toulouse, France), 2021-2023, in the Signals & Systems (SISY) track.

They cover three areas of aerospace engineering: **guidance, navigation & control**, **state estimation**, and **signal processing**. Each project folder has its own README covering the objective, method, equations, how to run it and the results.

## Projects

| Area | Project | Topics | Tools | Year |
|---|---|---|---|---|
| GNC | [Pitch control with anti-windup](guidance-navigation-control/pitch-control-anti-windup) | PID design on an unstable airframe, actuator rate saturation, describing-function (first-harmonic) limit-cycle analysis, anti-windup tuning | MATLAB, Simulink, Control System Toolbox | 2022 |
| GNC | [Spacecraft rendezvous](guidance-navigation-control/spacecraft-rendezvous-lqg) | Hill / Clohessy-Wiltshire equations, minimum-energy optimal control (Pontryagin), LQ, LQG, LQG/LTR, structured H∞ synthesis with `systune` | MATLAB, Control System & Symbolic Math Toolboxes | 2022 |
| Estimation | [IMU attitude Kalman filter](estimation-navigation/imu-attitude-kalman-filter) | 2D and quaternion 3D extended Kalman filters for a strapdown IMU (gyro, accelerometer, magnetometer) on simulated manoeuvres, gyro-bias estimation, tuning and RMSE comparison | MATLAB, Aerospace Toolbox | 2022 |
| Estimation | [Terrain-aided navigation](estimation-navigation/terrain-aided-navigation-particle-filter) | Bootstrap particle filter (SIR) locating an underwater vehicle from depth measurements and a GEBCO bathymetric map | MATLAB | 2022 |
| Estimation | [Frequency estimation of a complex exponential](estimation-navigation/complex-exponential-frequency-estimation) | Maximum-likelihood vs. phase-based estimators, Monte Carlo MSE vs. SNR, Cramér-Rao bound | MATLAB | 2022 |
| Signal processing | [Flutter mode identification](signal-processing/flutter-mode-identification) | Aeroelastic frequency-response identification, periodogram, Welch method, windowing, discrete Lyapunov equation | MATLAB, Signal Processing & Control System Toolboxes | 2022 |
| Signal processing | [Radar pulse detection](signal-processing/radar-pulse-detection) | Pulsed radar signal model, complex Gaussian noise, range matched filter, pulse vs. chirp (pulse compression) | MATLAB, Signal Processing Toolbox | 2021 |
| Signal processing | [Adaptive FIR filtering](signal-processing/adaptive-fir-filtering) | Active noise cancellation in a duct, optimal FIR synthesis, NLMS/LMS/RLS adaptation, Simulink simulation campaigns | MATLAB, Simulink | 2022-2023 |

## Skills demonstrated

- **Control:** classical (PID, margins, Bode/Nyquist), nonlinear (saturation, describing functions), optimal (LQ, LQG, LTR, Pontryagin), robust (structured H∞)
- **Estimation:** Kalman and extended Kalman filters, quaternion attitude kinematics, particle filters, maximum-likelihood estimation, Cramér-Rao bound
- **Signal processing:** spectral estimation (periodogram, Welch), matched filtering, adaptive filtering (NLMS, LMS, RLS)
- **MATLAB / Simulink:** state-space and transfer-function modelling, Simulink model design and linearisation (`linmod`), scripted simulation campaigns, Monte Carlo studies, Live Scripts, symbolic computation

## Repository layout

```
aerospace_projects/
├── guidance-navigation-control/
│   ├── pitch-control-anti-windup/
│   └── spacecraft-rendezvous-lqg/
├── estimation-navigation/
│   ├── imu-attitude-kalman-filter/
│   ├── terrain-aided-navigation-particle-filter/
│   └── complex-exponential-frequency-estimation/
└── signal-processing/
    ├── flutter-mode-identification/
    ├── radar-pulse-detection/
    └── adaptive-fir-filtering/
```

Each project follows the same structure:

| Folder | Contents |
|---|---|
| `src/` | MATLAB scripts and functions (entry points are listed in each README) |
| `models/` | Simulink models (`.slx`) |
| `data/` | input data (`.mat`, maps) |
| `lib/` | helper functions provided by the course |
| `figures/` | result figures |

## Running the code

- MATLAB **R2021b or later**. The toolboxes each project needs are listed in its README.
- Open MATLAB in the project folder and run the main script from `src/`. Every script sets up its own paths relative to its location, so it can be run from any working folder.
- Code comments are in **French** for the flutter-identification and frequency-estimation projects (as originally written) and in **English** for all the others.

## Author

**Santo Mancuso**, ISAE-SUPAERO. Some projects were done in pairs; the partner is credited in the project's README.
