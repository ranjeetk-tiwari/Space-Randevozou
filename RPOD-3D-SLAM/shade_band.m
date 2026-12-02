function shade_band(t1, t2, y_lim, rgb_color)
    patch([t1, t2, t2, t1], [y_lim(1), y_lim(1), y_lim(2), y_lim(2)], ...
          rgb_color, 'EdgeColor', 'none', 'FaceAlpha', 0.65);
end