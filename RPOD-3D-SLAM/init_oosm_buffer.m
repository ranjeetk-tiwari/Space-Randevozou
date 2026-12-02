function buf = init_oosm_buffer(buf_size)
    slot = struct('t', -1, 'x', zeros(16,1), 'P', eye(15), ...
                  'Phi', eye(15), 'upds', init_upd_pair(), 'n_upd', 0);
    buf.size  = buf_size;
    buf.head  = 0;
    buf.count = 0;
    buf.slots = repmat(slot, buf_size, 1);
end