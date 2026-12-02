function [x_out, P_out, Phi] = predict_mekf(x_in, P_in, w_meas, a_meas, dt, n_orb, F_vp, F_vv, Q_cont)
    p  = x_in(1:3);   v  = x_in(4:6);   q  = x_in(7:10);
    ba = x_in(11:13); bg = x_in(14:16);

    w_est = w_meas - bg;
    a_est = a_meas - ba;

    q_new = q + 0.5 * quat_mult(q, [0; w_est]) * dt;
    q_new = q_new / norm(q_new);

    R_mat = quat_to_rotmat(q);
    a_nav = R_mat * a_est + cw_accel(p, v, n_orb);
    p_new = p + v * dt + 0.5 * a_nav * dt^2;
    v_new = v + a_nav * dt;
    x_out = [p_new; v_new; q_new; ba; bg];

    F = zeros(15, 15);
    F(1:3,   4:6)   = eye(3);
    F(4:6,   1:3)   = F_vp;
    F(4:6,   4:6)   = F_vv;
    F(4:6,   7:9)   = -R_mat * skew(a_est);
    F(4:6,   10:12) = -R_mat;
    F(7:9,   7:9)   = -skew(w_est);
    F(7:9,   13:15) = -eye(3);

    Phi = eye(15) + F * dt + 0.5 * (F * F) * dt^2;

    G = zeros(15, 12);
    G(4:6,   1:3)   = -R_mat;
    G(7:9,   4:6)   = -eye(3);
    G(10:12, 7:9)   = eye(3);
    G(13:15, 10:12) = eye(3);

    P_out = Phi * P_in * Phi' + G * Q_cont * G' * dt;
    P_out = 0.5 * (P_out + P_out');
end