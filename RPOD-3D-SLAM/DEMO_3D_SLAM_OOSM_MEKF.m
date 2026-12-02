% =========================================================================
% Spacecraft 6-DoF Relative Navigation MEKF (RPOD 3D SLAM + OOSM Ring
% Buffer) with better (CW) orbital dynamics 
% Dynamics : Clohessy-Wiltshire (LVLH) + Strapdown IMU (100 Hz)
% Sensors  : Relative GNSS (1 Hz), 150ms-Delayed Anisotropic Star Tracker (5 Hz),
%            3D LiDAR ICP Pose (10 Hz)
% FDIR     : Mahalanobis / Chi-Square Innovation Gating + Multi-Sensor Fallback
% Latency  : 32-Slot Static Circular Ring Buffer (Retroactive Cross-Cov OOSM)
% =========================================================================
clc; clear; close all;
rng(42); % Fixed seed for reproducible live interview demo

%% 1. Orbital, Timing & OOSM Parameters
muE   = 3.986004419e14;         % Earth gravitational parameter [m^3/s^2]
Re    = 6378.137e3;             % Earth equatorial radius [m]
r0    = Re + 500e3;             % Target circular orbit radius (500 km LEO) [m]
n_orb = sqrt(muE / r0^3);       % Target mean orbital angular rate [rad/s]

dt    = 0.01;                   % IMU propagation rate: 100 Hz [s]
T_sim = 60.0;                   % Proximity approach duration [s]
N     = round(T_sim / dt);
t_vec = (0:N-1) * dt;

% Star Tracker Processing Latency (150 ms = 15 IMU ticks)
st_delay_s     = 0.15;
st_delay_ticks = round(st_delay_s / dt);
BUF_SIZE       = 32;            % Static ring buffer depth (320 ms horizon)

% Clohessy-Wiltshire linear Jacobian sub-blocks (LVLH frame)
F_vp = [ 3*n_orb^2,  0,         0;
         0,          0,         0;
         0,          0, -n_orb^2 ];
F_vv = [ 0,         2*n_orb,    0;
        -2*n_orb,    0,         0;
         0,          0,         0 ];

%% 2. Ground Truth Initialization & Sensor Noise Specs
p_true  = [6.0; -45.0; 2.5];             % Initial LVLH position [m]
v_true  = [-0.10; 1.20; -0.05];          % Initial LVLH velocity [m/s]
q_true  = [1; 0; 0; 0];                  % Initial attitude [qw; qx; qy; qz]
p_goal  = [0.0; -2.0; 0.0];              % Docking hold point (2 m behind V-bar)

ba_true = [0.015; -0.010; 0.012];        % True accel bias [m/s^2]
bg_true = [0.0020; -0.0015; 0.0010];     % True gyro bias [rad/s]

% IMU Noise Sigmas
sig_acc_n = 0.02;                        % Accel white noise [m/s^2]
sig_gyr_n = 0.001;                       % Gyro white noise [rad/s]
sig_ba_rw = 1e-4;                        % Accel bias random walk
sig_bg_rw = 1e-5;                        % Gyro bias random walk

% Exteroceptive Sensor Noise Covariances
sig_gnss     = 0.25;                     % Relative GNSS noise [m]
R_gnss       = (sig_gnss^2) * eye(3);

sig_st_cross = deg2rad(0.02);            % Star Tracker cross-boresight [rad]
sig_st_roll  = deg2rad(0.10);            % Star Tracker boresight roll (5x noisier)
R_st         = diag([sig_st_cross^2, sig_st_cross^2, sig_st_roll^2]);

sig_lidar_p  = 0.05;                     % LiDAR ICP position noise [m]
sig_lidar_q  = deg2rad(0.15);            % LiDAR ICP attitude noise [rad]
R_lidar      = blkdiag((sig_lidar_p^2)*eye(3), (sig_lidar_q^2)*eye(3));

%% 3. MEKF Initialization (Parallel: OOSM vs. Naive Delayed Fusion)
dq_init = [1; 0.5*deg2rad([2.0; -1.5; 3.0])];
dq_init = dq_init / norm(dq_init);

x0 = [ p_true + [1.5; -2.0; 1.0];
       v_true + [0.10; -0.15; 0.08];
       quat_mult(q_true, dq_init);
       zeros(3, 1);                      % Initial accel bias guess = 0
       zeros(3, 1) ];                    % Initial gyro bias guess  = 0

P0 = blkdiag( 3.0^2 * eye(3), ...
              0.5^2 * eye(3), ...
              deg2rad(5.0)^2 * eye(3), ...
              0.05^2 * eye(3), ...
              0.01^2 * eye(3) );

% Filter 1: Primary MEKF with OOSM Circular Ring Buffer
x_oosm = x0;  P_oosm = P0;
buf    = init_oosm_buffer(BUF_SIZE);

% Filter 2: Benchmark MEKF with Naive Delayed Star Tracker Fusion
x_naive = x0; P_naive = P0;

% Continuous physical IMU noise matrix (mapped via G)
Q_cont = blkdiag( (sig_acc_n^2)*eye(3), (sig_gyr_n^2)*eye(3), ...
                  (sig_ba_rw^2)*eye(3), (sig_bg_rw^2)*eye(3) );

% Chi-Square Fault Gate Thresholds (99.9% confidence, zero toolbox dependency)
gamma_3dof = 16.2662;                    % chi2inv(0.999, 3)
gamma_6dof = 22.4577;                    % chi2inv(0.999, 6)

% Pre-allocated Star Tracker Delay Pipeline (FIFO queue)
max_st_q  = 8;
st_q_tcap = zeros(1, max_st_q);
st_q_karr = zeros(1, max_st_q);
st_q_quat = zeros(4, max_st_q);
st_q_len  = 0;

%% 4. Static Pre-allocation of Logging Arrays
p_true_hist    = zeros(3, N);
p_est_hist     = zeros(3, N);
pos_err_oosm   = zeros(3, N);
att_err_oosm   = zeros(3, N);
att_err_naive  = zeros(3, N);
pos_3sig       = zeros(3, N);
att_3sig_deg   = zeros(3, N);
att_3sig_3d    = zeros(1, N);
ba_est_hist    = zeros(3, N);
bg_est_hist    = zeros(3, N);

% FDIR diagnostic logs [time, Mahalanobis_d2, rejected_flag]
gnss_log  = zeros(100, 3);  n_gnss  = 0;
st_log    = zeros(400, 3);  n_st    = 0;
lidar_log = zeros(700, 3);  n_lidar = 0;
st_naive_rej = 0;

%% 5. Main Real-Time Flight Loop (100 Hz)
fprintf('Running 60s RPOD 6-DoF MEKF + 150ms OOSM Benchmark (100 Hz)...\n');
tic;

for k = 1:N
    t = t_vec(k);

    % ---------------------------------------------------------------------
    % SIMULATED GROUND TRUTH (CW Dynamics + Target-Tracking Docking Slew)
    % ---------------------------------------------------------------------
    % ~1.5 deg/s docking slew (at 150ms delay -> ~0.22 deg phase lag if naive)
    w_cmd = [0.025*sin(0.25*t); 0.020*cos(0.20*t); 0.015];

    R_true     = quat_to_rotmat(q_true);
    a_cmd_lvlh = max(min(0.004*(p_goal - p_true) - 0.12*v_true, 0.08), -0.08);
    a_thrust_b = R_true' * a_cmd_lvlh;

    a_tot_true = R_true * a_thrust_b + cw_accel(p_true, v_true, n_orb);
    p_true     = p_true + v_true * dt + 0.5 * a_tot_true * dt^2;
    v_true     = v_true + a_tot_true * dt;
    q_true     = q_true + 0.5 * quat_mult(q_true, [0; w_cmd]) * dt;
    q_true     = q_true / norm(q_true);

    % Shared noisy biased IMU measurements
    w_meas = w_cmd      + bg_true + sig_gyr_n * randn(3, 1);
    a_meas = a_thrust_b + ba_true + sig_acc_n * randn(3, 1);

    % =====================================================================
    % A. PREDICTION STEP (Run identically for OOSM and Naive filters)
    % =====================================================================
    [x_oosm,  P_oosm,  Phi_oosm] = predict_mekf(x_oosm,  P_oosm,  w_meas, a_meas, dt, n_orb, F_vp, F_vv, Q_cont);
    [x_naive, P_naive, ~       ] = predict_mekf(x_naive, P_naive, w_meas, a_meas, dt, n_orb, F_vp, F_vv, Q_cont);

    % Collect sparse in-sequence update records at tick k for OOSM buffer
    slot_upds = init_upd_pair();
    n_slot_upd = 0;

    % =====================================================================
    % B. IN-SEQUENCE EXOCEPTIVE UPDATES (GNSS 1 Hz, LiDAR 10 Hz)
    % =====================================================================

    % 1. Relative GNSS (1 Hz) — Outage [20s, 35s], spoofing spike at 14s
    if mod(k - 1, 100) == 0 && ~(t >= 20.0 && t <= 35.0)
        z_gnss = p_true + sig_gnss * randn(3, 1);
        if abs(t - 14.0) < 1e-6
            z_gnss = z_gnss + [8.0; -6.0; 5.0];  % Injected GNSS fault
        end
        H_gnss = [eye(3), zeros(3, 12)];

        % OOSM filter update + record for retroactive smoothing
        [x_oosm, P_oosm, md, rej, upd] = modular_update( ...
            x_oosm, P_oosm, z_gnss, x_oosm(1:3), H_gnss, R_gnss, gamma_3dof);
        n_gnss = n_gnss + 1;
        gnss_log(n_gnss, :) = [t, md, rej];
        if ~rej
            n_slot_upd = n_slot_upd + 1;
            slot_upds(n_slot_upd) = upd;
        end

        % Naive filter update
        [x_naive, P_naive] = modular_update( ...
            x_naive, P_naive, z_gnss, x_naive(1:3), H_gnss, R_gnss, gamma_3dof);
    end

    % 2. 3D LiDAR ICP (10 Hz) — Outage [28s, 34s], MLI outliers at 18, 38, 52s
    if mod(k - 1, 10) == 0 && ~(t >= 28.0 && t <= 34.0)
        z_lp  = p_true + sig_lidar_p * randn(3, 1);
        dth_l = sig_lidar_q * randn(3, 1);
        dq_l  = [1; 0.5 * dth_l]; dq_l = dq_l / norm(dq_l);
        q_l   = quat_mult(q_true, dq_l);

        if any(abs(t - [18.0, 38.0, 52.0]) < 1e-6)
            z_lp = z_lp + [2.5; -3.0; 1.8];      % Injected specular MLI outlier
        end

        H_lid = zeros(6, 15);
        H_lid(1:3, 1:3) = eye(3);
        H_lid(4:6, 7:9) = eye(3);

        % OOSM filter update
        q_err = quat_mult(quat_inv(x_oosm(7:10)), q_l);
        if q_err(1) < 0, q_err = -q_err; end
        z_lid = [z_lp - x_oosm(1:3); 2.0 * q_err(2:4)];
        [x_oosm, P_oosm, md, rej, upd] = modular_update( ...
            x_oosm, P_oosm, z_lid, zeros(6, 1), H_lid, R_lidar, gamma_6dof);
        n_lidar = n_lidar + 1;
        lidar_log(n_lidar, :) = [t, md, rej];
        if ~rej
            n_slot_upd = n_slot_upd + 1;
            slot_upds(n_slot_upd) = upd;
        end

        % Naive filter update
        q_err_n = quat_mult(quat_inv(x_naive(7:10)), q_l);
        if q_err_n(1) < 0, q_err_n = -q_err_n; end
        z_lid_n = [z_lp - x_naive(1:3); 2.0 * q_err_n(2:4)];
        [x_naive, P_naive] = modular_update( ...
            x_naive, P_naive, z_lid_n, zeros(6, 1), H_lid, R_lidar, gamma_6dof);
    end

    % =====================================================================
    % C. STAR TRACKER CAPTURE (5 Hz) -> ENTER 150ms PROCESSING PIPELINE
    %    Sun-blinding dropout during [40s, 48s]
    % =====================================================================
    if mod(k - 1, 20) == 0 && ~(t >= 40.0 && t <= 48.0)
        dth_st   = [sig_st_cross; sig_st_cross; sig_st_roll] .* randn(3, 1);
        dq_n     = [1; 0.5 * dth_st]; dq_n = dq_n / norm(dq_n);
        q_st_cap = quat_mult(q_true, dq_n);

        if st_q_len < max_st_q
            st_q_len = st_q_len + 1;
            st_q_tcap(st_q_len)   = t;
            st_q_karr(st_q_len)   = k + st_delay_ticks;
            st_q_quat(:, st_q_len) = q_st_cap;
        end
    end

    % Push current tick (state, cov, Phi, in-sequence updates) to Ring Buffer
    buf = push_oosm_buffer(buf, t, x_oosm, P_oosm, Phi_oosm, slot_upds, n_slot_upd);

    % =====================================================================
    % D. DELAYED STAR TRACKER ARRIVAL (150 ms LATER)
    % =====================================================================
    if st_q_len > 0 && st_q_karr(1) == k
        t_cap    = st_q_tcap(1);
        q_st_arr = st_q_quat(:, 1);

        % Pop FIFO queue
        if st_q_len > 1
            st_q_tcap(1:st_q_len-1)   = st_q_tcap(2:st_q_len);
            st_q_karr(1:st_q_len-1)   = st_q_karr(2:st_q_len);
            st_q_quat(:, 1:st_q_len-1) = st_q_quat(:, 2:st_q_len);
        end
        st_q_len = st_q_len - 1;

        % --- FILTER 1 (OOSM): Retroactive Cross-Covariance Projection ---
        [x_oosm, P_oosm, md_oosm, rej_oosm] = fuse_oosm_st( ...
            buf, t_cap, q_st_arr, R_st, gamma_3dof, x_oosm, P_oosm);
        n_st = n_st + 1;
        st_log(n_st, :) = [t, md_oosm, rej_oosm];

        % Keep head slot synchronized with post-OOSM state
        if ~rej_oosm
            buf.slots(buf.head).x = x_oosm;
            buf.slots(buf.head).P = P_oosm;
        end

        % --- FILTER 2 (NAIVE): Fuse 150ms-old packet directly at t_k ---
        q_err_n = quat_mult(quat_inv(x_naive(7:10)), q_st_arr);
        if q_err_n(1) < 0, q_err_n = -q_err_n; end
        H_st = [zeros(3, 6), eye(3), zeros(3, 6)];
        [x_naive, P_naive, ~, rej_n] = modular_update( ...
            x_naive, P_naive, 2.0*q_err_n(2:4), zeros(3, 1), H_st, R_st, gamma_3dof);
        if rej_n, st_naive_rej = st_naive_rej + 1; end
    end

    % ---------------------------------------------------------------------
    % LOGGING METRICS
    % ---------------------------------------------------------------------
    p_true_hist(:, k)  = p_true;
    p_est_hist(:, k)   = x_oosm(1:3);
    pos_err_oosm(:, k) = x_oosm(1:3) - p_true;

    q_e_o = quat_mult(quat_inv(q_true), x_oosm(7:10));
    if q_e_o(1) < 0, q_e_o = -q_e_o; end
    att_err_oosm(:, k) = rad2deg(2.0 * q_e_o(2:4));

    q_e_n = quat_mult(quat_inv(q_true), x_naive(7:10));
    if q_e_n(1) < 0, q_e_n = -q_e_n; end
    att_err_naive(:, k) = rad2deg(2.0 * q_e_n(2:4));

    sig_diag           = sqrt(diag(P_oosm));
    pos_3sig(:, k)     = 3.0 * sig_diag(1:3);
    att_3sig_deg(:, k) = rad2deg(3.0 * sig_diag(7:9));
    att_3sig_3d(k)     = rad2deg(3.0 * sqrt(trace(P_oosm(7:9, 7:9))));
    ba_est_hist(:, k)  = x_oosm(11:13);
    bg_est_hist(:, k)  = x_oosm(14:16);
end

runtime_s = toc;

% Trim static FDIR logs
gnss_log  = gnss_log(1:n_gnss, :);
st_log    = st_log(1:n_st, :);
lidar_log = lidar_log(1:n_lidar, :);

%% 6. Console Performance Summary
err3D_pos       = sqrt(sum(pos_err_oosm.^2, 1));
err3D_att_oosm  = sqrt(sum(att_err_oosm.^2, 1));
err3D_att_naive = sqrt(sum(att_err_naive.^2, 1));
ss_idx          = t_vec >= 5.0;

rmse_att_oosm  = sqrt(mean(err3D_att_oosm(ss_idx).^2));
rmse_att_naive = sqrt(mean(err3D_att_naive(ss_idx).^2));
max_att_oosm   = max(err3D_att_oosm(ss_idx));
max_att_naive  = max(err3D_att_naive(ss_idx));
cons_oosm      = 100 * mean(err3D_att_oosm(ss_idx)  <= att_3sig_3d(ss_idx));
cons_naive     = 100 * mean(err3D_att_naive(ss_idx) <= att_3sig_3d(ss_idx));

fprintf('\n================ RPOD MEKF + OOSM PERFORMANCE SUMMARY ================\n');
fprintf('Execution Time (2 parallel filters, 6000 steps) : %.3f s\n', runtime_s);
fprintf('Steady-State 3D Position RMSE (OOSM, t>=5s)     : %.4f m\n', sqrt(mean(err3D_pos(ss_idx).^2)));
fprintf('--- 150ms Delayed Star Tracker Comparison (t>=5s) ---\n');
fprintf('  OOSM Ring Buffer -> 3D Att RMSE: %.4f deg | Peak: %.4f deg | Inside 3-sig: %.1f%%\n', ...
        rmse_att_oosm, max_att_oosm, cons_oosm);
fprintf('  Naive Delayed    -> 3D Att RMSE: %.4f deg | Peak: %.4f deg | Inside 3-sig: %.1f%%\n', ...
        rmse_att_naive, max_att_naive, cons_naive);
fprintf('  OOSM Accuracy Gain: %.2fx lower attitude RMSE\n', rmse_att_naive / rmse_att_oosm);
fprintf('--- FDIR Fault Rejection ---\n');
fprintf('  GNSS Rejected: %d/%d | LiDAR Rejected: %d/%d | ST (OOSM) Rejected: %d/%d (Naive: %d)\n', ...
        sum(gnss_log(:,3)), n_gnss, sum(lidar_log(:,3)), n_lidar, sum(st_log(:,3)), n_st, st_naive_rej);
fprintf('======================================================================\n\n');

%% 7. PLOTTING SUITE (5 Figures)

% --- FIGURE 1: 3D RPOD Relative Approach Trajectory (LVLH Frame) ---
figure('Name', 'Fig 1: 3D RPOD Trajectory', 'Color', 'w', 'Position', [40, 440, 620, 460]);
hold on; grid on;
plot3(p_true_hist(1,:), p_true_hist(2,:), p_true_hist(3,:), 'c-', 'LineWidth', 2.0, 'DisplayName', 'Ground Truth (CW)');
plot3(p_est_hist(1,:),  p_est_hist(2,:),  p_est_hist(3,:),  'b--', 'LineWidth', 1.6, 'DisplayName', 'MEKF + OOSM Estimate');
blk_idx = (t_vec >= 28.0) & (t_vec <= 34.0);
plot3(p_est_hist(1,blk_idx), p_est_hist(2,blk_idx), p_est_hist(3,blk_idx), ...
      'r-', 'LineWidth', 3.0, 'DisplayName', 'GNSS+LiDAR Blackout (IMU Coast)');
plot3(p_true_hist(1,1), p_true_hist(2,1), p_true_hist(3,1), 'go', 'MarkerSize', 9, 'MarkerFaceColor', 'g', 'DisplayName', 'Start (t=0s)');
plot3(0, 0, 0, 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r', 'DisplayName', 'Client Satellite (Docking Target)');
xlabel('Radial X (R-bar) [m]'); ylabel('Along-Track Y (V-bar) [m]'); zlabel('Cross-Track Z (H-bar) [m]');
title('RPOD 3D Relative Approach Trajectory (LVLH Frame)');
legend('Location', 'best'); view(35, 25);

% --- FIGURE 2: Position & Attitude Errors vs. +/- 3-Sigma Covariance Bounds ---
figure('Name', 'Fig 2: Errors & 3-Sigma Bounds', 'Color', 'w', 'Position', [680, 380, 900, 560]);
pos_labels = {'X Pos Err [m]', 'Y Pos Err [m]', 'Z Pos Err [m]'};
att_labels = {'Roll Err [deg]', 'Pitch Err [deg]', 'Yaw (Boresight) [deg]'};

for i = 1:3
    subplot(3, 2, 2*i - 1); hold on; grid on;
    ylim_p = [-0.6, 0.6];
    shade_band(28, 34, ylim_p, [1.0, 0.85, 0.85]);
    plot(t_vec,  pos_3sig(i,:), 'r--', 'LineWidth', 1.1);
    plot(t_vec, -pos_3sig(i,:), 'r--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
    plot(t_vec, pos_err_oosm(i,:), 'b-', 'LineWidth', 1.2);
    ylim(ylim_p); ylabel(pos_labels{i});
    if i == 1
        title('Position Error vs. \pm3\sigma (Shaded: GNSS+LiDAR Outage)');
        legend('GNSS+LiDAR Outage', '\pm3\sigma Bound', 'OOSM MEKF', 'Location', 'northeast');
    end
    if i == 3, xlabel('Time [s]'); end

    subplot(3, 2, 2*i); hold on; grid on;
    ylim_a = [-0.5, 0.5];
    shade_band(40, 48, ylim_a, [1.0, 0.94, 0.78]);
    plot(t_vec,  att_3sig_deg(i,:), 'r--', 'LineWidth', 1.1);
    plot(t_vec, -att_3sig_deg(i,:), 'r--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
    plot(t_vec, att_err_oosm(i,:), 'b-', 'LineWidth', 1.2);
    ylim(ylim_a); ylabel(att_labels{i});
    if i == 1
        title('Attitude Error vs. \pm3\sigma (Shaded: ST Sun-Blinded)');
        legend('ST Sun-Blinded', '\pm3\sigma Bound', 'OOSM MEKF', 'Location', 'northeast');
    end
    if i == 3, xlabel('Time [s]'); end
end
sgtitle('15-State MEKF + OOSM Consistency & Multi-Sensor Fault Resilience');

% --- FIGURE 3: IMU Bias Observability & Convergence ---
figure('Name', 'Fig 3: IMU Bias Convergence', 'Color', 'w', 'Position', [40, 40, 620, 440]);
colors = {'b', 'r', [0, 0.6, 0]}; axes_names = {'X', 'Y', 'Z'};

subplot(2, 1, 1); hold on; grid on;
for i = 1:3
    plot(t_vec, ba_est_hist(i,:), '-', 'Color', colors{i}, 'LineWidth', 1.4, 'DisplayName', ['Est b_{a,' axes_names{i} '}']);
    plot([0, T_sim], [ba_true(i), ba_true(i)], '--', 'Color', colors{i}, 'LineWidth', 1.1, 'HandleVisibility', 'off');
end
ylabel('Accel Bias [m/s^2]'); title('Accelerometer Bias Convergence (Dashed = Truth)');
legend('Location', 'eastoutside');

subplot(2, 1, 2); hold on; grid on;
for i = 1:3
    plot(t_vec, 1e3*bg_est_hist(i,:), '-', 'Color', colors{i}, 'LineWidth', 1.4, 'DisplayName', ['Est b_{g,' axes_names{i} '}']);
    plot([0, T_sim], 1e3*[bg_true(i), bg_true(i)], '--', 'Color', colors{i}, 'LineWidth', 1.1, 'HandleVisibility', 'off');
end
xlabel('Time [s]'); ylabel('Gyro Bias [mrad/s]');
title('Gyroscope Bias Convergence (Dashed = Truth)');
legend('Location', 'eastoutside');

% --- FIGURE 4: Chi-Square Fault Detection (Mahalanobis Distance d_M^2) ---
figure('Name', 'Fig 4: Chi-Square FDIR', 'Color', 'w', 'Position', [680, 40, 680, 480]);
subplot(3, 1, 1); hold on; grid on;
plot_fdir_channel(gnss_log, gamma_3dof, T_sim, 'Relative GNSS (1 Hz) — Spoofing Outlier at 14s, Outage 20-35s');
subplot(3, 1, 2); hold on; grid on;
plot_fdir_channel(st_log, gamma_3dof, T_sim, '150ms Delayed Star Tracker (OOSM Gate) — Sun-Blinded 40-48s');
subplot(3, 1, 3); hold on; grid on;
plot_fdir_channel(lidar_log, gamma_6dof, T_sim, '3D LiDAR ICP (10 Hz) — Specular Gold-MLI Outliers at 18s, 38s, 52s');
xlabel('Time [s]');
sgtitle('FDIR Health Monitor: Mahalanobis Distance d_M^2 vs. 99.9% Chi-Square Gate');

% --- FIGURE 5: 150ms Delayed Star Tracker — Naive Fusion vs. OOSM Ring Buffer ---
figure('Name', 'Fig 5: OOSM vs Naive Delayed Fusion', 'Color', 'w', 'Position', [180, 120, 960, 620]);

% Top Panel: 3D Attitude Error vs. 3-Sigma Envelope
subplot(2, 2, [1, 2]); hold on; grid on;
ylim_5a = [0, 0.42];
shade_band(40, 48, ylim_5a, [1.0, 0.94, 0.78]);
plot(t_vec, err3D_att_naive, 'r-',  'LineWidth', 1.4, 'DisplayName', 'Naive 150ms Delayed Fusion');
plot(t_vec, err3D_att_oosm,  'b-',  'LineWidth', 1.6, 'DisplayName', 'OOSM Ring Buffer (Cross-Cov Projection)');
plot(t_vec, att_3sig_3d,     'm--', 'LineWidth', 1.2, 'DisplayName', '3\sigma 3D Attitude Bound');
xlim([5, T_sim]); ylim(ylim_5a);
xlabel('Time [s]'); ylabel('3D Attitude Error [deg]');
title('150ms Delayed Star Tracker: 3D Attitude Error & Covariance Consistency (t \geq 5s)');
legend('ST Sun-Blinded', 'Naive 150ms Delayed Fusion', 'OOSM Ring Buffer', '3\sigma 3D Bound', 'Location', 'northeast');

% Bottom-Left Panel: Roll-Axis Phase Lag Visualization
subplot(2, 2, 3); hold on; grid on;
plot(t_vec, att_err_naive(1,:), 'r-', 'LineWidth', 1.3, 'DisplayName', 'Naive (Sinusoidal Phase Lag)');
plot(t_vec, att_err_oosm(1,:),  'b-', 'LineWidth', 1.5, 'DisplayName', 'OOSM (Zero-Lag Aligned)');
plot(t_vec,  att_3sig_deg(1,:), 'k--', 'LineWidth', 1.0, 'DisplayName', '\pm3\sigma Roll');
plot(t_vec, -att_3sig_deg(1,:), 'm--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
xlim([5, 40]); ylim([-0.30, 0.30]);
xlabel('Time [s]'); ylabel('Roll Error [deg]');
title('Roll-Axis Phase Lag (-\omega_x \Delta t_{delay}) vs. OOSM');
legend('Location', 'best');

% Bottom-Right Panel: Steady-State RMSE & Peak Error Bar Benchmark
subplot(2, 2, 4); hold on; grid on;
b = bar([rmse_att_naive, rmse_att_oosm; max_att_naive, max_att_oosm]);
b(1).FaceColor = [0.85, 0.25, 0.25];
b(2).FaceColor = [0.15, 0.45, 0.85];
set(gca, 'XTick', [1, 2], 'XTickLabel', {'Steady-State RMSE', 'Peak 3D Error'});
ylabel('3D Attitude Error [deg]');
ylim([0, 1.25 * max_att_naive]);
title(sprintf('Accuracy Gain: %.1fx Lower RMSE | Consistency: %.0f%% vs %.0f%%', ...
      rmse_att_naive / rmse_att_oosm, cons_oosm, cons_naive));
legend('Naive 150ms Delayed', 'OOSM Ring Buffer', 'Location', 'northwest');

% Annotate exact bar heights
bar_vals = [rmse_att_naive, rmse_att_oosm; max_att_naive, max_att_oosm];
for row = 1:2
    text(row - 0.15, bar_vals(row, 1) + 0.015, sprintf('%.3f^\\circ', bar_vals(row, 1)), ...
         'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', [0.7, 0.1, 0.1]);
    text(row + 0.15, bar_vals(row, 2) + 0.015, sprintf('%.3f^\\circ', bar_vals(row, 2)), ...
         'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', [0.1, 0.3, 0.7]);
end

sgtitle('Out-of-Sequence Measurement (OOSM) Benchmark: 150ms Star Tracker Latency');