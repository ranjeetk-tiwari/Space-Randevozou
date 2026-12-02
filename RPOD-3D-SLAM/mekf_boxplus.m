function x_out = mekf_boxplus(x_in, dx)
    x_out        = x_in;
    x_out(1:3)   = x_in(1:3)   + dx(1:3);
    x_out(4:6)   = x_in(4:6)   + dx(4:6);
    x_out(11:13) = x_in(11:13) + dx(10:12);
    x_out(14:16) = x_in(14:16) + dx(13:15);

    dq    = [1; 0.5 * dx(7:9)];
    dq    = dq / norm(dq);
    q_new = quat_mult(x_in(7:10), dq);
    x_out(7:10) = q_new / norm(q_new);
end