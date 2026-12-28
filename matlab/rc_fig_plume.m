function rc_fig_plume()
%RC_FIG_PLUME  Fig. 3, expected plume after 15 years.
%   RC_FIG_PLUME compares the Monte Carlo solution with one run of implicit steps of the
%   length theta and with the mean recharge.

    P = rc_paths();
    c = rc_colors();
    M = load(fullfile(P.res, 'e1_mc_S0.001.mat'));
    D = load(fullfile(P.res, 'e1_det.mat'));
    S = D.S;
    q = 3;
    w = 7.1;
    h = w / 2;

    F = {log10(S.T), M.first(:, q), M.mean(:, q), D.be(:, q), D.mi(:, q)};
    nm = {'Transmissivity and initial plume', 'One realization', ...
        'Expected concentration, 600 realizations', ...
        'One run, implicit steps \Deltat = \theta', 'One run, mean recharge'};

    f = rc_fig_new(19, 15.3);
    mx = max([M.mean(:, q); D.be(:, q); D.mi(:, q)]);
    x0 = [1.3 9.8];
    y0 = [10.6 5.88 1.15];
    pos = [1 1; 2 1; 1 2; 2 2; 1 3];

    for k = 1:5
        a = rc_axes_cm(f, [x0(pos(k, 1)) y0(pos(k, 2)) w h]);
        [X, Y, Z] = rc_field(S.x, S.y, F{k}, S.Lx, S.Ly, 5);

        if k == 1
            imagesc(a, X(1, :), Y(:, 1), Z);
            colormap(a, rc_rainbow(256));
            clim(a, [1 3.8]);
            [X1, Y1] = meshgrid(S.x, S.y);
            contour(a, X1, Y1, reshape(S.C0, S.ny, S.nx), [0.5 0.5], ...
                'Color', 'w', 'LineWidth', 3);
            contour(a, X1, Y1, reshape(S.C0, S.ny, S.nx), [0.5 0.5], 'Color', 'k', ...
                'LineWidth', 1.4);

            cb = rc_colorbar(a, [x0(1) + w + 0.15 y0(1) 0.22 h], '');
            cb.Ticks = [1 2 3];
            cb.TickLabels = {'10', '100', '1000'};
            text(a, w + 0.12, h + 0.13, 'm^2/d', 'Units', 'centimeters', 'FontSize', 9.35, ...
                'VerticalAlignment', 'bottom');
        else
            imagesc(a, X(1, :), Y(:, 1), max(Z, 0));
            colormap(a, rc_plume_map(256));
            clim(a, [0 mx]);
            contour(a, X, Y, Z, [0.1 0.3 0.5 0.7 0.9] * mx, 'Color', c.ink, 'LineWidth', 0.45);
        end

        set(a, 'XTick', 0:500:2000, 'YTick', 0:250:1000);
        rc_frame(a, [0 S.Lx], [0 S.Ly]);

        if pos(k, 1) == 1
            ylabel(a, 'y (m)');
        else
            set(a, 'YTickLabel', []);
        end
        if k == 5, xlabel(a, 'x (m)'); end
        rc_panel(a, char(96 + k), nm{k});
        if k == 4, last = a; end
    end

    cb = rc_colorbar(last, [17.4 y0(2) 0.3 y0(1) + h - y0(2)], 'Concentration C/C_0');
    cb.Ticks = 0:0.05:0.3;

    % (f) Solute along the flow
    a = rc_axes_cm(f, [x0(2) y0(3) w h]);
    x = S.x;
    g = @(v) sum(reshape(v, S.ny, S.nx), 1) * S.d * S.nb;
    h1 = area(a, x, g(M.mean(:, q)), 'FaceColor', c.band, 'EdgeColor', c.light, 'LineWidth', 1);
    h2 = plot(a, x, g(D.be(:, q)), '-', 'Color', c.blue, 'LineWidth', 1.5);
    h3 = plot(a, x, g(D.mi(:, q)), '--', 'Color', c.orange, 'LineWidth', 1.5);

    set(a, 'YGrid', 'on', 'XTick', 0:500:2000);
    xlim(a, [0 S.Lx]);
    ylim(a, [0 320]);
    xlabel(a, 'x (m)');
    ylabel(a, 'Solute per metre / C_0 (m^2)', 'FontSize', 9.35);
    rc_legend(a, [h1 h2 h3], {'600 realizations', 'implicit steps \Deltat = \theta', ...
        'mean recharge'}, 'Location', 'northeast');
    rc_panel(a, 'f', 'Solute along the flow');

    rc_fig_save(f, 'Fig_03');
end
