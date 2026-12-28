function rc_fig_scheme()
%RC_FIG_SCHEME  Fig. 1, what the two equations read of a random recharge.
%   RC_FIG_SCHEME draws a random recharge and its clock (one realization of the test
%   aquifer), the effect on a plume (sketch), and the deterministic input of the flow
%   equation and of the transport equation.

    P = rc_paths();
    c = rc_colors();
    yr = 365.25;
    L = load(fullfile(P.res, 'e1_mc_S0.001.mat'), 'tobs', 'cumobs');
    D = load(fullfile(P.res, 'e1_det.mat'), 'S');

    t = [0; L.tobs(:)] / yr;
    cum = [0; L.cumobs(:, 3)];
    tau = cum / D.S.rbar / yr;
    f = rc_fig_new(19, 11.6);

    % (a) Random recharge
    a = rc_axes_cm(f, [1.25 7.0 4.35 3.75]);
    r = diff(cum) * 1000;
    h1 = bar(a, (t(1:end - 1) + t(2:end)) / 2, r, 1, 'FaceColor', c.blue, 'EdgeColor', 'none');

    m = D.S.rbar * mean(diff(t)) * yr * 1000;
    h2 = plot(a, [0 15], [m m], '--', 'Color', c.orange, 'LineWidth', 1.3);
    xlim(a, [0 15]);
    ylim(a, [0 1.45 * max(r)]);
    set(a, 'YGrid', 'on', 'XTick', 0:5:15, 'YTick', 0:200:800);

    xlabel(a, 'Time (yr)');
    ylabel(a, 'Recharge (mm in 30 d)');
    rc_legend(a, [h1 h2], {'events', 'mean recharge'}, 'Location', 'northeast');
    rc_panel(a, 'a', 'Random recharge');

    % (b) Its clock
    a = rc_axes_cm(f, [7.05 7.0 3.95 3.75]);
    g = linspace(0, 15, 1500);
    y = interp1(t, tau, g, 'linear', 'extrap');
    up = max(y, g);
    lo = min(y, g);

    fill(a, [g fliplr(g)], [up fliplr(g)], 0.55 * c.blue + 0.45, 'EdgeColor', 'none', ...
        'FaceAlpha', 0.45);
    fill(a, [g fliplr(g)], [lo fliplr(g)], 0.55 * c.orange + 0.45, 'EdgeColor', 'none', ...
        'FaceAlpha', 0.45);

    plot(a, g, g, '--', 'Color', c.orange, 'LineWidth', 1.3);
    plot(a, g, y, '-', 'Color', c.blue, 'LineWidth', 1.5);
    xlim(a, [0 15]);
    ylim(a, [0 20]);
    set(a, 'YGrid', 'on', 'XTick', 0:5:15, 'YTick', 0:5:20);

    text(a, 7.4, 12.9, 'ahead', 'Color', c.blue, 'HorizontalAlignment', 'right');
    text(a, 5.6, 1.7, 'behind', 'Color', c.orange);
    xlabel(a, 'Time (yr)');
    ylabel(a, 'Rain clock \tau (yr)');
    rc_panel(a, 'b', 'Its clock');

    sketch(f, c);
    boxes(f, c);
    rc_fig_save(f, 'Fig_01');
end

function sketch(f, c)
% cross-section of the aquifer with the plume at three positions of the clock

    a = rc_axes_cm(f, [11.55 6.55 7.2 4.35]);
    axis(a, 'off');
    xlim(a, [0 7.2]);
    ylim(a, [-0.52 3.83]);
    x = linspace(0.15, 6.0, 200);
    s = (x - x(1)) / (x(end) - x(1));

    top = 3.12 - 0.62 * s.^1.5;
    w = 0.62 + 1.72 * sqrt(1 - 0.62 * s.^2);
    b = 0.62;
    patch(a, [x fliplr(x)], [w fliplr(top)], [0.935 0.885 0.79], 'EdgeColor', 'none');
    patch(a, [x fliplr(x)], [0 * x + b fliplr(w)], [0.80 0.90 0.97], 'EdgeColor', 'none');
    patch(a, [0.15 7.05 7.05 0.15], [0.40 0.40 b b], [0.56 0.53 0.49], 'EdgeColor', 'none');
    patch(a, [6.0 7.05 7.05 6.0], [b b w(end) w(end)], [0.42 0.68 0.90], 'EdgeColor', 'none');
    plot(a, x, top, '-', 'Color', [0.45 0.36 0.24], 'LineWidth', 1.1);
    plot(a, [x 7.05], [w w(end)], '-', 'Color', c.water, 'LineWidth', 1.3);
    plot(a, [6.0 6.0], [w(end) top(end)], '-', 'Color', [0.45 0.36 0.24], 'LineWidth', 1.1);
    plot(a, [0.15 0.15], [b top(1)], '-', 'Color', c.ink, 'LineWidth', 1.1);

    for q = 0.6:0.75:5.9
        h = interp1(x, top, q);
        plot(a, [q q], h + [0.24 0.62], '-', 'Color', c.blue, 'LineWidth', 1.3);
        patch(a, q + [-0.085 0.085 0], h + [0.27 0.27 0.07], c.blue, 'EdgeColor', 'none');
    end

    p = [1.25 2.85 4.55];
    yp = [1.44 1.35 1.20];
    plot(a, [0.45 5.85], [1.485 1.085], '-', 'Color', 0.6 * c.water + 0.4, 'LineWidth', 0.8);
    patch(a, 5.93 - [0 0.2 0.2], 1.08 + [0 0.10 -0.065], 0.6 * c.water + 0.4, ...
        'EdgeColor', 'none');

    m = rc_plume_map(64);
    th = linspace(0, 2 * pi, 90);

    for k = 1:3
        al = 0.45 + 0.55 * (k == 2);

        for u = 1:-0.1:0.1
            col = m(round(6 + 54 * (1 - u)), :);
            patch(a, p(k) + 0.56 * u * cos(th), yp(k) + 0.27 * u * sin(th), ...
                al * col + (1 - al) * [0.80 0.90 0.97], 'EdgeColor', 'none');
        end

        if k == 2
            st = '-';
        else
            st = ':';
        end
        plot(a, p(k) + 0.57 * cos(th), yp(k) + 0.28 * sin(th), st, 'Color', c.ink, ...
            'LineWidth', 0.8);
    end

    tx = {'dry years', 'mean recharge', 'wet years'; 'behind', 'in time', 'ahead'};
    cl = {c.orange, c.ink, c.blue};
    xt = [1.0 2.9 4.78];
    for k = 1:3
        text(a, xt(k), 0.32, tx(:, k), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontSize', 8.8, 'Color', cl{k});
    end

    text(a, 6.52, w(end) + 0.17, {'river', 'or sea'}, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', 9.35, 'Color', c.water);
    text(a, 0.28, 2.72, 'divide', 'FontSize', 9.35);

    text(a, 5.55, 2.10, 'water table', 'FontSize', 9.35, 'Color', c.water, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    text(a, 0, 3.81, '\bf(c)\rm  The rain moves a plume', 'FontSize', 10.45, ...
        'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
end

function boxes(f, c)
% the two equations and their deterministic inputs

    a = rc_axes_cm(f, [0 0 19 6.1]);
    axis(a, 'off');
    xlim(a, [0 19]);
    ylim(a, [0 6.1]);
    lx = {'Interpreter', 'latex', 'FontSize', 12.65, 'VerticalAlignment', 'middle'};
    x0 = [0.3 9.65];
    w = 9.05;
    cl = {c.blue, c.orange};

    hd = {'(d)  Flow: the recharge is a source', '(e)  Transport: the recharge is a factor'};
    eq = {['$S\,\displaystyle\frac{\partial h}{\partial t}=\nabla\!\cdot(T\nabla ' ...
        'h)+R(t)\,\rho+Q_0$'], ...
        ['$\displaystyle\frac{\partial C}{\partial t}=\frac{R(t)}{\bar ' ...
        'r}\,\bigl(\mathcal{L}C+g\bigr)$']};
    rd = {{'The heads read the variance W(k_i) of the recharge', ...
        'over the memories 1/k_i of the aquifer.'}, ...
        {'A plume reads one number, the variance time \theta,', ...
        'whatever the storage. No series can replace the rain.'}};

    for k = 1:2
        x = x0(k);
        rectangle(a, 'Position', [x 0.2 w 5.45], 'FaceColor', 'w', 'EdgeColor', cl{k}, ...
            'LineWidth', 0.9);
        rectangle(a, 'Position', [x 5.05 w 0.6], 'FaceColor', cl{k}, 'EdgeColor', cl{k}, ...
            'LineWidth', 0.9);

        text(a, x + 0.25, 5.35, hd{k}, 'Color', 'w', 'FontWeight', 'bold', ...
            'FontSize', 10.45, 'VerticalAlignment', 'middle');
        text(a, x + w / 2, 4.38, eq{k}, lx{:}, 'HorizontalAlignment', 'center');
        text(a, x + w / 2, 3.38, rd{k}, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'FontSize', 9.35);

        rectangle(a, 'Position', [x + 0.25 0.4 w - 0.5 2.45], 'Curvature', 0.06, ...
            'FaceColor', 0.10 * cl{k} + 0.90, 'EdgeColor', 'none');
        text(a, x + 0.45, 2.60, 'Deterministic input', 'FontWeight', 'bold', ...
            'Color', 0.85 * cl{k}, 'VerticalAlignment', 'middle');
    end

    text(a, x0(1) + 0.45, 1.75, {'a few cosines or regular pulses with the same W(k_i),', ...
        'or the mean recharge, started in an aquifer at rest'}, ...
        'VerticalAlignment', 'middle', 'FontSize', 9.35);
    text(a, x0(1) + 0.45, 0.80, 'gives the mean and the covariance of all heads', ...
        'FontWeight', 'bold', 'VerticalAlignment', 'middle');
    text(a, x0(2) + 0.45, 1.93, ...
        ['$\bigl(\mathcal{I}-\frac{\theta}{2}\mathcal{L}\bigr)\frac{\partial\bar ' ...
        'c}{\partial t}=\mathcal{L}\bar c+g$'], lx{:}, 'FontSize', 12.1);
    text(a, x0(2) + 0.45, 1.27, ...
        'or implicit steps \Deltat = \theta, or more dispersion \theta|v|/2', ...
        'VerticalAlignment', 'middle', 'FontSize', 9.35);
    text(a, x0(2) + 0.45, 0.80, 'gives the expected concentration', 'FontWeight', 'bold', ...
        'VerticalAlignment', 'middle');
end
