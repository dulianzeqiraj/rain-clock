function rc_fig_rain()
%RC_FIG_RAIN  Fig. 5, recharge at Fushe-Kuqe, 1981-2025.
%   RC_FIG_RAIN draws the annual totals, the departure of the rain clock from the
%   calendar, the function W, and the variance time against the length of the blocks.

    P = rc_paths();
    c = rc_colors();
    F = load(fullfile(P.res, 'fk_rain.mat'));
    b = F.base;
    n = size(F.annual, 1);
    y = F.years(1) + (1:n)';
    v = F.annual(:, b);
    m = mean(v);
    wet = 0.35 * [1 1 1] + 0.65 * c.blue;
    dry = 0.35 * [1 1 1] + 0.65 * c.orange;
    f = rc_fig_new(19, 12.4);

    % (a) Recharge from the soil balance
    a = rc_axes_cm(f, [1.35 7.35 7.6 4.3]);
    h1 = bar(a, y(v >= m), v(v >= m), 'BarWidth', 0.8, 'FaceColor', wet, 'EdgeColor', 'none');
    h2 = bar(a, y(v < m), v(v < m), 'BarWidth', 0.8, 'FaceColor', dry, 'EdgeColor', 'none');
    d = min(diff(y(v < m)));
    h2.BarWidth = 0.8 / d;
    h1.BarWidth = 0.8 / min(diff(y(v >= m)));

    h3 = plot(a, [y(1) - 1 y(end) + 1], [m m], '-', 'Color', c.ink, 'LineWidth', 1);
    xlim(a, [y(1) - 1 y(end) + 1]);
    ylim(a, [0 1200]);
    set(a, 'YGrid', 'on', 'XTick', 1985:5:2025, 'YTick', 0:200:1200);
    xlabel(a, 'Hydrological year (September to August)');
    ylabel(a, 'Recharge (mm/yr)');

    rc_legend(a, [h1 h2 h3], {'above the mean', 'below the mean', ...
        sprintf('mean, %.0f mm/yr', m)}, 'Location', 'northwest');
    rc_panel(a, 'a', 'Recharge from the soil balance');

    % (b) The rain clock of the record
    a = rc_axes_cm(f, [11.05 7.35 7.6 4.3]);
    t = F.tc(:)';
    r = F.clock_R(:)';
    fill(a, [t t(end) t(1)], [max(r, 0) 0 0], wet, 'EdgeColor', 'none', 'FaceAlpha', 0.55);
    fill(a, [t t(end) t(1)], [min(r, 0) 0 0], dry, 'EdgeColor', 'none', 'FaceAlpha', 0.55);
    plot(a, [1981 2026], [0 0], '-', 'Color', c.ink, 'LineWidth', 0.6);

    h1 = plot(a, t, r, '-', 'Color', c.blue, 'LineWidth', 1.5);
    h2 = plot(a, t, F.clock_P, '-', 'Color', c.grey, 'LineWidth', 1);
    e = [F.clock_min_t F.clock_min; F.clock_max_t F.clock_max];
    plot(a, e(:, 1), e(:, 2), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', c.ink, 'LineWidth', 1);

    text(a, e(1, 1) + 0.8, e(1, 2) - 0.12, sprintf('%s%.1f yr, end of 2002', char(8722), ...
        -e(1, 2)), 'FontSize', 9.35, 'VerticalAlignment', 'top');
    text(a, e(2, 1), e(2, 2) + 0.16, sprintf('+%.1f yr, spring 2013', e(2, 2)), ...
        'FontSize', 9.35, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center');

    xlim(a, [1981 2026]);
    ylim(a, [-4 2]);
    set(a, 'YGrid', 'on', 'XTick', 1985:5:2025);
    xlabel(a, 'Year');
    ylabel(a, 'Clock minus calendar (yr)');
    rc_legend(a, [h1 h2], {'recharge', 'rainfall'}, 'Location', 'southwest');
    rc_panel(a, 'b', 'The rain clock of the record');

    % (c) What a reservoir reads
    a = rc_axes_cm(f, [1.35 1.2 7.6 4.3]);
    x = F.mem_d / 365.25;
    h4 = plot(a, [x(1) x(end)], F.R_theta(b) * [1 1], '--', 'Color', c.blue, 'LineWidth', 0.9);
    h1 = plot(a, x, F.W_R, '-', 'Color', c.blue, 'LineWidth', 1.7);
    h2 = plot(a, x, F.W_season, '-', 'Color', c.orange, 'LineWidth', 1.5);
    h3 = plot(a, x, F.W_P, '-', 'Color', c.grey, 'LineWidth', 1.2);

    set(a, 'XScale', 'log', 'XTick', [0.02 0.05 0.1 0.2 0.5 1 2 5 10], 'YGrid', 'on', ...
        'XGrid', 'on', 'XMinorGrid', 'off', 'XMinorTick', 'off');
    a.XTickLabel = {'0.02', '0.05', '0.1', '0.2', '0.5', '1', '2', '5', '10'};
    xlim(a, [x(1) x(end)]);
    ylim(a, [0 0.5]);
    xlabel(a, 'Memory of the reservoir 1/k (yr)');
    ylabel(a, '$W(k)\,/\,\bar r^{\,2}\ \mathrm{(yr)}$', 'Interpreter', 'latex', 'FontSize', 11);

    rc_legend(a, [h1 h2 h3 h4], {'recharge', 'average year of the recharge', 'rainfall', ...
        'variance time \theta_1'}, 'Location', 'northeast');
    rc_panel(a, 'c', 'What a reservoir reads');

    % (d) Variance time from the record
    a = rc_axes_cm(f, [11.05 1.2 7.6 4.3]);
    B = 1:5;
    k = floor(n ./ B);
    s = sqrt(2 ./ (k - 1));
    cl = {c.blue, c.grey};
    Y = {F.R_thetaB(b, :), F.P_thetaB(:)'};
    h = gobjects(1, 2);

    for j = 1:2
        q = B + 0.12 * (j - 1.5);
        plot(a, [q; q], [Y{j} .* (1 - s); Y{j} .* (1 + s)], '-', 'Color', cl{j}, ...
            'LineWidth', 1.1);
        h(j) = plot(a, q, Y{j}, 'o', 'Color', cl{j}, 'MarkerFaceColor', cl{j}, 'MarkerSize', 5);
    end

    for j = [1 3]
        text(a, B(j) + 0.1, Y{1}(j), sprintf('%.2f yr', Y{1}(j)), 'FontSize', 9.35, ...
            'VerticalAlignment', 'middle');
    end

    xlim(a, [0.6 5.4]);
    ylim(a, [0 0.4]);
    set(a, 'XTick', B, 'YGrid', 'on');
    xlabel(a, 'Length of the blocks B (yr)');
    ylabel(a, 'Variance time \theta_B (yr)');
    rc_legend(a, h, {'recharge', 'rainfall'}, 'Location', 'northwest');
    rc_panel(a, 'd', 'Variance time from the record');
    rc_fig_save(f, 'Fig_05');
end
