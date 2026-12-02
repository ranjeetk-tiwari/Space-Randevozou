function q_inv = quat_inv(q)
    q_inv = [q(1); -q(2:4)] / (q' * q);
end