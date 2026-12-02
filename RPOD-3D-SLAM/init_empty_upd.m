function upd = init_empty_upd()
    upd = struct('dim', 0, 'H', zeros(6,15), 'K', zeros(15,6), ...
                 'S', zeros(6,6), 'S_inv', zeros(6,6), 'nu', zeros(6,1));
end
