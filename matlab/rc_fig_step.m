function rc_fig_step()
%RC_FIG_STEP  Fig. 4, error against the time step.
%   RC_FIG_STEP draws the error of the expected concentration for two implicit schemes in
%   the steady mean flow. Lines: against the exact mean for exponential events. Open
%   symbols: against the Monte Carlo solution.

    P = rc_paths();
    c = rc_colors();
    R = jsondecode(fileread(fullfile(P.res, 'e1_steps.json')));
    Q = jsondecode(fileread(fullfile(P.res, 'e1_same.json')));
    th = R.theta_yr;
    k = R.stored;

    f = rc_fig_new(12, 8.4);
    a = rc_axes_cm(f, [1.45 1.15 10.2 6.9]);
    yl = [0.1 100];
    xl = [0.045 5.6];
    fl = 100 * Q.sampling(1, 3);

    patch(a, xl([1 2 2 1]), [yl(1) yl(1) fl fl], c.band, 'EdgeColor', 'none', ...
        'FaceAlpha', 0.55);
    set(a, 'XScale', 'log', 'YScale', 'log');
    plot(a, [th th], yl, '-', 'Color', c.light, 'LineWidth', 1);

    h1 = plot(a, R.step_yr, 100 * R.be_exact, '-', 'Color', c.blue, 'LineWidth', 1.7);
    h2 = plot(a, R.step_yr, 100 * R.cn_exact, '-', 'Color', c.orange, 'LineWidth', 1.7);
    s = {'o', 'MarkerFaceColor', 'w', 'MarkerSize', 4.5, 'LineWidth', 0.9};
    plot(a, R.step_yr(k), 100 * R.be_mc(k), s{:}, 'Color', c.blue);
    plot(a, R.step_yr(k), 100 * R.cn_mc(k), s{:}, 'Color', c.orange);
    h0 = plot(a, nan, nan, s{:}, 'Color', c.ink);
    set(a, 'XTick', [0.05 0.1 0.2 0.5 1 2 5], 'XTickLabel', {'0.05', '0.1', '0.2', '0.5', ...
        '1', '2', '5'}, 'YTick', [0.1 0.2 0.5 1 2 5 10 20 50 100], ...
        'YTickLabel', {'0.1', '0.2', '0.5', '1', '2', '5', '10', '20', '50', '100'}, ...
        'XGrid', 'on', 'YGrid', 'on', 'XMinorGrid', 'off', 'YMinorGrid', 'off', ...
        'XMinorTick', 'off', 'YMinorTick', 'off');

    xlim(a, xl);
    ylim(a, yl);
    xlabel(a, 'Time step \Deltat (yr)');
    ylabel(a, 'Error of the expected concentration (%)');
    text(a, th * 1.06, 0.125, '\Deltat = \theta', 'Color', c.ink);
    text(a, 0.049, fl * 0.86, {'sampling error of the', '600 realizations'}, ...
        'Color', c.grey, 'FontSize', 9.35, 'VerticalAlignment', 'top');

    rc_legend(a, [h1 h2 h0], {'backward Euler, against the exact mean', ...
        'Crank-Nicolson, against the exact mean', ...
        'the same, against the Monte Carlo solution'}, 'Location', 'northwest');
    rc_fig_save(f, 'Fig_04');
end
