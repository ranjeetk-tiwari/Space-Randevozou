function buf = push_oosm_buffer(buf, t, x_post, P_post, Phi, upds, n_upd)
    buf.head  = mod(buf.head, buf.size) + 1;
    buf.count = min(buf.count + 1, buf.size);
    buf.slots(buf.head).t     = t;
    buf.slots(buf.head).x     = x_post;
    buf.slots(buf.head).P     = P_post;
    buf.slots(buf.head).Phi   = Phi;
    buf.slots(buf.head).upds  = upds;
    buf.slots(buf.head).n_upd = n_upd;
end