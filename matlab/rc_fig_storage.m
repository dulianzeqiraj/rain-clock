function rc_fig_storage()
%RC_FIG_STORAGE  Fig. 2, storage in the test aquifer.
%   RC_FIG_STORAGE draws the variance of the accumulated flow against time, and the
%   standard deviation of the heads against the memory of the aquifer.

    P = rc_paths();
    c = rc_colors();
    R = load(fullfile(P.res, 'e3_storage.mat'));
    yr = 365.25;
    f = rc_fig_new(19, 8.0);

    % (a) Accumulated flow at x = 1000 m
    a = rc_axes_cm(f, [1.4 1.2 7.2 5.95]);
    k = [2 4 5 6];
    ramp = [0.10 0.70 0.62; 0.16 0.55 0.86; 0.12 0.33 0.70; 0.16 0.14 0.42];
    plot(a, [0 20], [1 1], '-', 'Color', c.light, 'LineWidth', 1);
    dy = [0.03 -0.015 0 0];

    for j = 1:numel(k)
        y = R.mc_ratio(2, :, k(j));
        plot(a, [0 R.t_yr], [0 R.th_ratio(2, :, k(j))], '-', 'Color', ramp(j, :), ...
            'LineWidth', 1.6);

        plot(a, [1; 1] * R.t_yr, [1 - R.se_ratio; 1 + R.se_ratio] * y, '-', ...
            'Color', ramp(j, :), 'LineWidth', 0.7);
        plot(a, R.t_yr, y, 'o', 'Color', ramp(j, :), 'MarkerFaceColor', 'w', ...
            'MarkerSize', 3.6, 'LineWidth', 0.9);

        m = R.memory_d(k(j));
        if m < 300
            s = sprintf('%.0f d', m);
        else
            s = sprintf('%.1f yr', m / yr);
        end

        text(a, 20.6, R.th_ratio(2, end, k(j)) + dy(j), ...
            sprintf('S = %g (%s)', R.sto(k(j)), s), 'Color', ramp(j, :), 'FontSize', 9.35);
    end

    xlim(a, [0 20]);
    ylim(a, [0 1.5]);
    set(a, 'YGrid', 'on', 'XTick', 0:5:20, 'YTick', 0:0.25:1.25);
    xlabel(a, 'Time (yr)');
    ylabel(a, 'Relative variance');

    h1 = plot(a, nan, nan, '-', 'Color', c.ink, 'LineWidth', 1.6);
    h2 = plot(a, nan, nan, 'o-', 'Color', c.ink, 'MarkerFaceColor', 'w', 'MarkerSize', 3.6, ...
        'LineWidth', 0.7);
    rc_legend(a, [h1 h2], {'one switch-on run', sprintf('Monte Carlo, %d runs', R.nr)}, ...
        'Location', 'north');
    rc_panel(a, 'a', 'Accumulated flow at x = 1000 m');

    % (b) Heads after 20 years
    a = rc_axes_cm(f, [12.75 1.2 6.0 5.95]);
    cl = {c.blue, c.orange, c.aqua};
    m = R.memory_d / yr;
    x = logspace(-3, 1, 60);
    hh = plot(a, x, sqrt((R.theta_d / yr) / 2 ./ x), '--', 'Color', c.grey, 'LineWidth', 1);
    h = gobjects(1, 3);

    for j = 1:3
        h(j) = plot(a, m, squeeze(R.th_cvh(j, end, :)), '-', 'Color', cl{j}, 'LineWidth', 1.5);
        plot(a, m, squeeze(R.mc_cvh(j, end, :)), 'o', 'Color', cl{j}, ...
            'MarkerFaceColor', 'w', 'MarkerSize', 4.2, 'LineWidth', 1);
    end

    set(a, 'XScale', 'log', 'YScale', 'log', 'XGrid', 'on', 'YGrid', 'on', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'XTick', 10.^(-3:1), ...
        'XTickLabel', {'0.001', '0.01', '0.1', '1', '10'}, 'YTick', [0.1 0.2 0.5 1 2 5 10], ...
        'YTickLabel', {'0.1', '0.2', '0.5', '1', '2', '5', '10'});
    xlim(a, [1.2e-3 12]);
    ylim(a, [0.12 10]);

    xlabel(a, 'Memory of the aquifer 1/k_1 (yr)');
    ylabel(a, 'Standard deviation / mean of the head');
    rc_legend(a, [h hh], {'x = 500 m', 'x = 1000 m', 'x = 1500 m', '(\theta k_1/2)^{1/2}'}, ...
        'Location', 'southwest');
    rc_panel(a, 'b', 'Heads after 20 years');
    rc_fig_save(f, 'Fig_02');
end
