function rc_fig_wells()
%RC_FIG_WELLS  Fig. 11, wells of Fushe-Kuqe.
%   RC_FIG_WELLS draws the response of two wells to a change of the quality of the
%   recharge and to a patch, Monte Carlo solution against one run, and the uncertainty of
%   a travel time caused by the rain and by the parameters.

    P = rc_paths();
    c = rc_colors();
    T = load(fullfile(P.res, 'fk_mc.mat'));
    N = load(fullfile(P.res, 'fk_param.mat'));
    F = load(fullfile(P.res, 'fk_rain.mat'));
    th = [F.R_theta(F.base) F.R_thetaB(F.base, 3)];

    [~, wp] = sort(max(T.steady{2}, [], 2), 'descend');
    w2 = setdiff(T.names(wp), {T.patch_well}, 'stable');
    pick = {T.patch_well, T.patch_well, w2{1}};
    cs = [1 2 2];
    s = {'change everywhere', 'patch', 'patch'};
    f = rc_fig_new(19, 12.6);
    t = 1:T.years;

    for i = 1:3
        a = rc_axes_cm(f, [1.3 + (i - 1) * 6.25, 7.35, 4.8, 3.9]);
        j = find(strcmp(T.names, pick{i}));
        q = T.mc_q{cs(i), 1};
        o = T.one_q{cs(i)};
        g = @(z, k) reshape(z(j, :, k), 1, []);
        y = T.steady{cs(i)}(j, :);

        h1 = fill(a, [t fliplr(t)], [g(q, 1) fliplr(g(q, 3))], c.band, 'EdgeColor', c.light, ...
            'LineWidth', 0.5);
        h2 = plot(a, t, g(q, 2), '-', 'Color', c.light, 'LineWidth', 3.2);
        h4 = plot(a, t, g(o, 2), '-', 'Color', c.blue, 'LineWidth', 1.4);
        h3 = plot(a, t, g(o, 1), '-', 'Color', c.blue, 'LineWidth', 0.8);
        plot(a, t, g(o, 3), '-', 'Color', c.blue, 'LineWidth', 0.8);
        h5 = plot(a, T.s, y, '--', 'Color', c.orange, 'LineWidth', 1.3);

        xlim(a, [0 T.years]);
        ylim(a, [0 1.1 * max([g(q, 3) g(o, 3)])]);
        set(a, 'YGrid', 'on', 'XTick', 0:20:100);
        xlabel(a, 'Time (yr)');
        if i == 1, ylabel(a, 'Relative concentration'); end
        rc_panel(a, char(96 + i), sprintf('Well %s, %s', pick{i}, s{i}));

        if i == 2
            e = [g(q, 1); g(q, 3)];
            m = interp1(T.s, y, 20);
            plot(a, [20 20], e(:, 20), '-', 'Color', c.ink, 'LineWidth', 1);
            h6 = plot(a, 20, m, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', c.orange, ...
                'MarkerEdgeColor', c.ink);
            rc_legend(a, h6, ...
                {sprintf('after 20 yr: %.2f\n(%.2f to %.2f)', m, e(1, 20), e(2, 20))}, ...
                'Location', 'northeast', 'Color', 'none');
        end

        if i == 1
            u = rc_legend(a, [h1 h2 h3 h4 h5], {'Monte Carlo, 5 to 95%', 'median', ...
                'one run with the clock, 5 and 95%', 'median', 'mean recharge'}, ...
                'Orientation', 'horizontal');
        end
    end

    u.Units = 'centimeters';
    u.Position = [1.3 12.1 17.3 0.4];

    % (d) Uncertainty of a travel time: rain against parameters
    a = rc_axes_cm(f, [1.3 1.2 17.3 4.3]);
    xl = [0.5 200];
    yl = [0.005 1];
    x = logspace(log10(xl(1)), log10(xl(2)), 80);
    n = numel(T.names);
    ep = [min(N.eps) max(N.eps)];

    fl = [0.55 1; 0.16 0.25];
    fill(a, [x fliplr(x)], [sqrt(th(1) ./ x) fliplr(sqrt(th(2) ./ x))], ...
        0.45 + 0.55 * c.blue, 'EdgeColor', c.blue, 'LineWidth', 0.8, 'FaceAlpha', fl(1));
    fill(a, [x fliplr(x)], [sqrt(th(1) ./ x) fliplr(sqrt(th(2) ./ x))] / 4, ...
        0.45 + 0.55 * c.aqua, 'EdgeColor', c.aqua, 'LineWidth', 0.8, 'FaceAlpha', fl(1));

    fill(a, xl([1 2 2 1]), ep([1 1 2 2]), 0.6 + 0.4 * c.orange, 'EdgeColor', c.orange, ...
        'LineWidth', 0.8, 'FaceAlpha', 0.7);
    plot(a, xl, [0.1 0.1], '--', 'Color', c.grey, 'LineWidth', 0.9);
    A = N.age_q(2, :);
    plot(a, A, N.eps, 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);
    plot(a, A, sqrt(th(2) ./ A), 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', c.ink, 'LineWidth', 0.8);

    set(a, 'XScale', 'log', 'YScale', 'log', 'XGrid', 'on', 'YGrid', 'on', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'XTick', [0.5 1 2 5 10 20 50 100 200], ...
        'XTickLabel', {'0.5', '1', '2', '5', '10', '20', '50', '100', '200'}, ...
        'YTick', [0.005 0.01 0.02 0.05 0.1 0.2 0.5 1], 'YTickLabel', {'0.5', '1', '2', '5', ...
        '10', '20', '50', '100'}, 'TickLength', [0.0045 0.0045]);
    xlim(a, xl);
    ylim(a, yl);

    p = [min(N.t_equal(:)) max(N.t_equal(:))];
    plot(a, [1; 1] * p, [yl(1); ep(1)] * [1 1], ':', 'Color', c.ink, 'LineWidth', 0.9);
    text(a, sqrt(prod(p)), 0.0075, sprintf('equal at %.1f to %.1f yr', p), 'FontSize', 9.35, ...
        'HorizontalAlignment', 'center', 'BackgroundColor', 'w', 'Margin', 1);
    q = th / 0.01;
    plot(a, q, [0.1 0.1], 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', c.blue, ...
        'MarkerEdgeColor', 'w');
    text(a, sqrt(prod(q)), 0.112, sprintf('%.0f and %.0f yr', q), 'FontSize', 9.35, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');

    xlabel(a, 'Travel time in the mean flow (yr)');
    ylabel(a, 'Relative standard deviation (%)');
    z = -atand(0.5 * (4.3 / log10(yl(2) / yl(1))) / (17.3 / log10(xl(2) / xl(1))));
    v = {'FontSize', 9.35, 'HorizontalAlignment', 'center'};
    text(a, 9, ep(2) * 1.06, 'parameters of the model', v{:}, 'VerticalAlignment', 'bottom');
    text(a, 4, 0.94 * sqrt(th(1) / 4), 'rain, all flow follows it', v{:}, ...
        'VerticalAlignment', 'top', 'Rotation', z);
    text(a, 9, 0.94 * sqrt(th(1) / 9) / 4, 'rain, a quarter of the flow follows it', v{:}, ...
        'VerticalAlignment', 'top', 'Rotation', z);
    text(a, 105, 0.15, sprintf('the %d wells', n), 'FontSize', 9.35);
    rc_panel(a, 'd', 'Uncertainty of a travel time: rain against parameters');
    rc_fig_save(f, 'Fig_11');
end
