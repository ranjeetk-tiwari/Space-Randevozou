# 6-DoF Spacecraft RPOD Relative Navigation (3D SLAM + MEKF + OOSM)

![MATLAB](https://img.shields.io/badge/MATLAB-R2020b%2B-0076A8?logo=mathworks&logoColor=white)
![Dependencies](https://img.shields.io/badge/Toolbox_Dependencies-None-brightgreen)
![Architecture](https://img.shields.io/badge/Filter-15--State_MEKF_%2B_OOSM-blue)

A self-contained, flight-software-oriented MATLAB simulation of **6-DoF Relative Navigation (3D SLAM)** for spacecraft **Rendezvous, Proximity Operations, and Docking (RPOD)** in the target-centered Local-Vertical-Local-Horizontal (LVLH) frame.

Built around a deterministic **online 15-state Multiplicative Extended Kalman Filter (MEKF)** rather than a variable-runtime batch smoother, the architecture fuses asynchronous multi-rate sensors (**IMU, Relative GNSS, Anisotropic Star Tracker, and 3D LiDAR / Optical 6-DoF Pose**) with built-in **Chi-Square FDIR fault isolation** and a **32-slot static circular ring buffer** for **Out-of-Sequence Measurement (OOSM)** latency compensation—eliminating 150 ms Star Tracker phase lag with **zero IMU re-integration**.

---

## Key Features

* **Manifold-Correct 15-State MEKF:** Tracks a 16-D nominal state (including unit quaternion $\mathbf{q} \in S^3$) paired with a minimal, non-singular $15 \times 15$ tangent-space error covariance ($\delta\boldsymbol{\theta} \in \mathbb{R}^3$). Uses multiplicative attitude resets ($\hat{\mathbf{q}} \otimes \delta\mathbf{q}$), shortest-arc double-cover sign protection ($\text{sgn}(\delta q_w)$), and Joseph-stabilized covariance updates.
* **Clohessy-Wiltshire (CW) Relative Orbital Dynamics:** Integrates relative gravity-gradient and Coriolis coupling in the rotating LVLH frame alongside 100 Hz strapdown IMU propagation and online accelerometer/gyroscope bias estimation.
* **Zero-Reintegration OOSM Ring Buffer:** Compensates for **150 ms Star Tracker processing latency** using a fixed 32-slot circular buffer (~55 KB static RAM equivalent in C++, zero heap allocation). Walks forward across cached state transition matrices $\mathbf{\Phi}_{j,j-1}$ and sparse intermediate update records to project delayed innovations straight onto the current state via exact cross-covariance $\mathbf{K}_{k,d} = P_{k,d}\mathbf{H}_d^T\mathbf{S}_d^{-1}$ (with sub-tick SLERP support).
* **Mahalanobis / Chi-Square FDIR Gate:** Automatically isolates and rejects GNSS multipath/spoofing spikes and specular gold-MLI LiDAR outliers at 99.9% confidence, seamlessly falling back onto remaining healthy sensors and CW+IMU coasting during blackouts.
* **Anisotropic Star Tracker Modeling:** Explicitly models realistic optical boresight roll degradation ($5\times$ noisier around the boresight axis than cross-boresight pitch/yaw).
* **Zero Toolbox Dependencies:** Pure base MATLAB implementation—no Statistics, Aerospace, or Navigation Toolbox required.

---

## Mathematical Architecture

### 1. State-Space Formulation
* **16-D Nominal State:**
  $$\mathbf{x} = \begin{bmatrix} \mathbf{p}^T & \mathbf{v}^T & \mathbf{q}^T & \mathbf{b}_a^T & \mathbf{b}_g^T \end{bmatrix}^T \in \mathbb{R}^{16}$$
* **15-D Error State (for Covariance $P \in \mathbb{R}^{15\times 15}$):**
  $$\delta\mathbf{x} = \begin{bmatrix} \delta\mathbf{p}^T & \delta\mathbf{v}^T & \delta\boldsymbol{\theta}^T & \delta\mathbf{b}_a^T & \delta\mathbf{b}_g^T \end{bmatrix}^T \in \mathbb{R}^{15}$$

### 2. Clohessy-Wiltshire Relative Dynamics (LVLH Frame)
For a circular target orbit of radius $r_0$ and mean motion $n = \sqrt{\mu_E / r_0^3}$, relative translational motion driven by rotated thruster specific force $\mathbf{a}_T = \mathbf{R}(\mathbf{q})(\mathbf{a}_{\text{meas}} - \mathbf{b}_a)$ obeys:

$$\ddot{x} = 3n^2 x + 2n\dot{y} + a_{Tx}, \qquad \ddot{y} = -2n\dot{x} + a_{Ty}, \qquad \ddot{z} = -n^2 z + a_{Tz}$$

### 3. Retroactive OOSM Cross-Covariance Projection
When a measurement captured at delayed timestamp $t_d$ arrives at current step $t_k$, instead of rolling back and re-integrating the nonlinear IMU history, the ring buffer propagates only the cross-covariance $P_{jd} \leftarrow \mathbf{\Phi}_{j,j-1}P_{jd}$ across $j = d+1, \dots, k$ (applying sparse retroactive smoothing only on ticks where intermediate GNSS/LiDAR updates occurred) and projects the gated innovation directly onto the current state:

$$\mathbf{K}_{k,d} = P_{k,d}\mathbf{H}_d^T\mathbf{S}_d^{-1}, \qquad \hat{\mathbf{x}}_{k\vert{}k}^+ = \hat{\mathbf{x}}_{k\vert{}k}^- \boxplus \mathbf{K}_{k,d}\boldsymbol{\nu}_d, \qquad P_{k\vert{}k}^+ = P_{k\vert{}k}^- - \mathbf{K}_{k,d}\mathbf{S}_d\mathbf{K}_{k,d}^T$$

---

## Sensor Suite & Simulated Fault Scenario

The 60-second benchmark simulates a 500 km LEO proximity approach from $[6, -45, 2.5]\text{ m}$ toward a 2 m V-bar hold point under a $\sim 1.5^\circ/\text{s}$ docking slew, with simultaneous sensor faults injected to stress-test FDIR and latency handling:

| Sensor | Rate | Measurement Model | Noise Spec ($1\sigma$) | Injected Space Faults / Outages |
| :--- | :--- | :--- | :--- | :--- |
| **IMU (Gyro + Accel)** | 100 Hz | Specific force & angular rate (with true biases $\mathbf{b}_a, \mathbf{b}_g$) | $0.02\text{ m/s}^2$, $1\text{ mrad/s}$ | Continuous backbone (nonzero initial bias error) |
| **Relative GNSS** | 1 Hz | 3-DoF LVLH relative position | $0.25\text{ m}$ | Multipath/spoofing spike at **14 s**; full outage **20–35 s** |
| **Star Tracker** | 5 Hz | 3-DoF quaternion residual ($\boldsymbol{\nu} = 2\,\text{sgn}(\delta q_w)\,\delta\mathbf{q}_v$) | $0.02^\circ$ cross, $0.10^\circ$ roll | **150 ms processing delay**; Sun-blinding dropout **40–48 s** |
| **3D LiDAR (ICP) / Vision** | 10 Hz | 6-DoF loosely coupled relative pose | $0.05\text{ m}$, $0.15^\circ$ | Outage **28–34 s** (6 s dual blackout with GNSS); specular MLI outliers at **18 s, 38 s, 52 s** |

---

## Benchmark Results (150 ms Star Tracker Latency)

Running two parallel MEKF instances on identical sensor data (`rng(42)`, steady-state $t \ge 5\text{ s}$):

| Estimator Variant | Steady-State 3D Att. RMSE | Peak 3D Att. Error | $3\sigma$ Consistency | IMU Re-Integration |
| :--- | :---: | :---: | :---: | :---: |
| **Naive Delayed Fusion** (fuses 150 ms stale packet at $t_k$) | $0.1939^\circ$ | $0.3457^\circ$ | $56.3\%$ | None |
| **OOSM Ring Buffer** (retroactive cross-cov projection) | **$0.0449^\circ$** | **$0.1512^\circ$** | **$100.0\%$** | **None** |

* **4.3x reduction** in steady-state 3D attitude RMSE during target-tracking slews.
* **100% fault rejection** on injected GNSS spoofing and specular LiDAR MLI outliers with zero state glitches.
* **~0.048 m** steady-state 3D position RMSE, maintaining bounded drift across the 6-second dual GNSS+LiDAR blackout.

---

## Diagnostic Output Figures

Running the script automatically generates five engineering figures:

1. **Fig 1 — 3D RPOD Approach Trajectory (LVLH):** Ground truth vs. MEKF trajectory, highlighting the 6-second dual GNSS+LiDAR blackout coast segment.
2. **Fig 2 — Position & Attitude Errors vs. $\pm 3\sigma$ Bounds:** Demonstrates honest covariance inflation during dual blackout (28–34 s), anisotropic Star Tracker boresight roll bounds, and resilience during Sun-blinding (40–48 s).
3. **Fig 3 — IMU Bias Observability & Convergence:** Online convergence of estimated $\hat{\mathbf{b}}_a$ and $\hat{\mathbf{b}}_g$ to ground truth.
4. **Fig 4 — Chi-Square FDIR Health Monitor:** Log-scale Mahalanobis distance $d_M^2$ vs. 99.9% Chi-Square gates ($\gamma_3 = 16.27$, $\gamma_6 = 22.46$) marking rejected sensor spikes.
5. **Fig 5 — OOSM vs. Naive 150 ms Delayed Fusion:** 3D attitude error envelope, roll-axis sinusoidal phase-lag isolation ($-\omega_x \Delta t_{\text{delay}}$), and RMSE/peak error bar comparison.

---

## Quick Start

1. Clone the repository:
   ```bash
   git clone [https://github.com/](https://github.com/)<your-username>/<your-repo-name>.git
   cd <your-repo-name>
   ```
2. Open MATLAB (R2020b or newer recommended) and run:
   ```matlab
   DEMO_3D_SLAM_OOSM_MEKF
   ```
   All 5 figures and the console performance benchmark execute in under 1 second.

---

## Roadmap & Flight-Software Extensions

* [ ] **C++17 / Eigen Static Implementation:** Port `OosmRingBuffer<32>` and `predict_mekf` to deterministic, MISRA-friendly C++ with zero dynamic memory allocation for embedded flight OBC / ROS2 deployment.
* [ ] **Uncooperative Tumbling Target Estimation:** Augment state vector with target angular velocity $\boldsymbol{\omega}_t$ propagated via Euler's torque-free rigid-body dynamics ($\mathbf{J}\dot{\boldsymbol{\omega}}_t + \boldsymbol{\omega}_t \times \mathbf{J}\boldsymbol{\omega}_t = \mathbf{0}$).
* [ ] **Tightly Coupled Optical / LiDAR Residuals:** Replace loosely coupled 6-DoF pose pseudo-measurements with direct point-to-plane LiDAR or monocular keypoint reprojection residuals to handle planar geometric degeneracy.
* [ ] **Nonlinear Elliptical & Perturbed Dynamics:** Extend CW propagation to Tschauner-Hempel (eccentric target orbits) and Schweighart-Sedwick (differential $J_2$) models.

---

## Author

**Ranjeet Kumar Tiwari** — Research Scientist (Autonomous Navigation, Bayesian State Estimation & Sensor Fusion).
