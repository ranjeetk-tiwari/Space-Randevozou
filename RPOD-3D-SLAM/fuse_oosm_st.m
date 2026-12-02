function [x_curr, P_curr, md_sq, is_rejected] = fuse_oosm_st(buf, t_cap, q_st, R_st, gamma_thresh, x_curr, P_curr)
    md_sq = 0; is_rejected = true;
    if buf.count < 2, return; end

    % 1. Locate delayed capture slot d in static circular buffer
    steps_back = -1;
    for s = 0:(buf.count - 1)
        idx = mod(buf.head - 1 - s, buf.size) + 1;
        if buf.slots(idx).t <= t_cap + 1e-9
            steps_back = s;
            break;
        end
    end
    if steps_back < 0, return; end

    idx_d  = mod(buf.head - 1 - steps_back, buf.size) + 1;
    slot_d = buf.slots(idx_d);

    % 2. Forward walk j = d+1 ... k: Cross-covariance propagation ONLY (Zero IMU math!)
    dx_d = zeros(15, 1);
    P_dd = slot_d.P;
    P_jd = slot_d.P;

    for s = (steps_back - 1):-1:0
        idx_j  = mod(buf.head - 1 - s, buf.size) + 1;
        slot_j = buf.slots(idx_j);
        P_jd   = slot_j.Phi * P_jd;

        % Sparse retroactive smoothing for any intermediate GNSS/LiDAR updates
        for u_i = 1:slot_j.n_upd
            u   = slot_j.upds(u_i);
            m   = u.dim;
            H_j = u.H(1:m, :);
            K_j = u.K(:, 1:m);
            S_j = u.S(1:m, 1:m);
            Si  = u.S_inv(1:m, 1:m);
            n_j = u.nu(1:m);

            K_dj = P_jd' * H_j' * Si;
            dx_d = dx_d + K_dj * n_j;
            P_dd = P_dd - K_dj * S_j * K_dj';
            P_jd = (eye(15) - K_j * H_j) * P_jd;
        end
    end

    % 3. Reconstruct smoothed delayed attitude (+ sub-tick SLERP if fractional delay)
    x_d_sm = mekf_boxplus(slot_d.x, dx_d);
    if steps_back > 0
        idx_next  = mod(buf.head - 1 - (steps_back - 1), buf.size) + 1;
        slot_next = buf.slots(idx_next);
        dt_seg    = slot_next.t - slot_d.t;
        if dt_seg > 1e-6 && abs(t_cap - slot_d.t) > 1e-6
            alpha  = min(max((t_cap - slot_d.t) / dt_seg, 0), 1);
            dq_seg = quat_mult(quat_inv(slot_d.x(7:10)), slot_next.x(7:10));
            if dq_seg(1) < 0, dq_seg = -dq_seg; end
            dq_a   = [1; alpha * dq_seg(2:4)];
            dq_a   = dq_a / norm(dq_a);
            x_d_sm(7:10) = quat_mult(x_d_sm(7:10), dq_a);
            x_d_sm(7:10) = x_d_sm(7:10) / norm(x_d_sm(7:10));
        end
    end

    % 4. Delayed Star Tracker innovation & Chi-Square Fault Gate
    q_err = quat_mult(quat_inv(x_d_sm(7:10)), q_st);
    if q_err(1) < 0, q_err = -q_err; end
    nu_d  = 2.0 * q_err(2:4);

    H_st  = [zeros(3, 6), eye(3), zeros(3, 6)];
    S_d   = H_st * P_dd * H_st' + R_st;
    md_sq = nu_d' * (S_d \ nu_d);

    if md_sq > gamma_thresh
        return; % Reject anomalous delayed Star Tracker packet
    end

    % 5. Direct Cross-Time Projection onto Current State (t_k)
    K_kd        = (P_jd * H_st') / S_d;
    x_curr      = mekf_boxplus(x_curr, K_kd * nu_d);
    P_curr      = P_curr - K_kd * S_d * K_kd';
    P_curr      = 0.5 * (P_curr + P_curr');
    is_rejected = false;
end