function a_cw = cw_accel(p, v, n)
    a_cw = [ 3*n^2*p(1) + 2*n*v(2);
            -2*n*v(1);
            -n^2*p(3) ];
end