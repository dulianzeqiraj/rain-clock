function rc_fig_clock()
%RC_FIG_CLOCK  Fig. 2, the rain clock in the test aquifer.
%   RC_FIG_CLOCK draws the accumulated recharge, and the concentration against calendar
%   time and against the clock. The eight realizations are those whose recharge after 15
%   years has the ranks 5, 18, 31, 44, 56, 69, 82 and 95% of all, from the driest (orange)
%   to the wettest (blue).

    P = rc_paths();
    c = rc_colors();
    yr = 365.25;

    M = load(fullfile(P.res, 'e1_mc_S0.001.mat'));
    D = load(fullfile(P.res, 'e1_det.mat'));
    S = D.S;
    o = 2;

    t = [0; M.tobs(:)] / yr;
    tau = [zeros(1, size(M.cumobs, 2)); M.cumobs] / S.rbar / yr;
    th = S.theta / yr;
    s = D.s / yr;

    [~, i] = sort(tau(end, :));
    j = i(round([0.05 0.18 0.31 0.44 0.56 0.69 0.82 0.95] * numel(i)));
    C = [zeros(1, size(M.Cobs, 3)); squeeze(double(M.Cobs(o, :, :)))];
    q = [0.60 0.20 0.04; 0.86 0.36 0.14; 0.93 0.57 0.36; 0.77 0.65 0.58; 0.58 0.67 0.78; ...
        0.36 0.60 0.88; 0.13 0.40 0.78; 0.06 0.20 0.50];

    f = rc_fig_new(19, 7.0);
    a = cell(1, 3);
    for k = 1:3
        a{k} = rc_axes_cm(f, [1.3 + (k - 1) * 6.25 1.15 4.8 5.05]);
        set(a{k}, 'YGrid', 'on', 'XGrid', 'on', 'XTick', 0:5:20);
    end

    x = linspace(0, 15, 200);
    b = a{1};
    h3 = fill(b, [x fliplr(x)], [x - sqrt(th * x), fliplr(x + sqrt(th * x))], c.band, ...
        'EdgeColor', 'none');

    for k = 1:8
        plot(b, t, tau(:, j(k)), '-', 'Color', q(k, :), 'LineWidth', 0.9);
    end
    h1 = plot(b, x, x, 'k--', 'LineWidth', 1.3);

    xlim(b, [0 15]);
    ylim(b, [0 24]);
    set(b, 'YTick', 0:5:20);
    xlabel(b, 'Calendar time (yr)');
    ylabel(b, 'Rain clock \tau (yr)');
    rc_legend(b, [h1 h3], {'mean recharge', '\pm one standard deviation'}, ...
        'Location', 'northwest');

    b = a{2};
    for k = 1:8
        plot(b, t, C(:, j(k)), '-', 'Color', q(k, :), 'LineWidth', 0.9);
    end
    h1 = plot(b, s, D.Cobs(o, :), 'k--', 'LineWidth', 1.3);
    rc_legend(b, h1, {'mean recharge'}, 'Location', 'northwest');
    xlim(b, [0 15]);
    xlabel(b, 'Calendar time (yr)');
    ylabel(b, 'Concentration C/C_0');

    b = a{3};
    h2 = plot(b, s, D.Cobs(o, :), '-', 'Color', c.light, 'LineWidth', 4.5);
    for k = 1:8
        h = plot(b, tau(:, j(k)), C(:, j(k)), '-', 'Color', q(k, :), 'LineWidth', 0.9);
        if k == 2, h1 = h; end
    end

    xlim(b, [0 15]);
    xlabel(b, 'Rain clock \tau (yr)');
    ylabel(b, 'Concentration C/C_0');
    rc_legend(b, [h1 h2], {'eight random recharges', 'one run, mean recharge'}, ...
        'Location', 'northwest');

    yl = [0 1.4 * max(D.Cobs(o, :))];
    ylim(a{2}, yl);
    ylim(a{3}, yl);
    nm = {'Accumulated recharge', 'Against the calendar', 'Against the rain clock'};
    for k = 1:3, rc_panel(a{k}, char(96 + k), nm{k}); end

    rc_fig_save(f, 'Fig_02');
end
