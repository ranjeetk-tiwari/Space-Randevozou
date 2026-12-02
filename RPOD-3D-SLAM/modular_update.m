function [x_out, P_out, md_sq, is_rejected, upd] = modular_update(x_in, P_in, z, h, H, R, gamma_thresh)
    nu    = z - h;
    S     = H * P_in * H' + R;
    md_sq = nu' * (S \ nu);
    upd   = init_empty_upd();

    if md_sq > gamma_thresh
        x_out       = x_in;
        P_out       = P_in;
        is_rejected = true;
        return;
    end

    is_rejected = false;
    S_inv = inv(S);
    K     = P_in * H' * S_inv;
    dx    = K * nu;
    x_out = mekf_boxplus(x_in, dx);

    I_KH  = eye(15) - K * H;
    P_out = I_KH * P_in * I_KH' + K * R * K';
    P_out = 0.5 * (P_out + P_out');

    % Populate sparse update record for OOSM retroactive smoothing
    m = length(nu);
    upd.dim           = m;
    upd.H(1:m, :)     = H;
    upd.K(:, 1:m)     = K;
    upd.S(1:m, 1:m)   = S;
    upd.S_inv(1:m,1:m)= S_inv;
    upd.nu(1:m)       = nu;
end
