function plot_fdir_channel(log_mat, thresh, T_sim, title_str)
    acc = log_mat(:, 3) == 0;
    rej = log_mat(:, 3) == 1;
    semilogy(log_mat(acc, 1), log_mat(acc, 2), 'b.', 'MarkerSize', 9, 'DisplayName', 'Accepted');
    if any(rej)
        semilogy(log_mat(rej, 1), log_mat(rej, 2), 'rx', 'MarkerSize', 10, 'LineWidth', 2.0, 'DisplayName', 'Rejected Fault');
    end
    semilogy([0, T_sim], [thresh, thresh], 'r--', 'LineWidth', 1.3, 'DisplayName', sprintf('Gate \\gamma = %.1f', thresh));
    set(gca, 'YScale', 'log');
    xlim([0, T_sim]);
    ylim([0.05, max(100, 3*max(log_mat(:, 2)))]);
    ylabel('d_M^2');
    title(title_str);
    legend('Location', 'northeast');
end