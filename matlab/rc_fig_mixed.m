function rc_fig_mixed()
%RC_FIG_MIXED  Fig. 7, test aquifer with a river and a well.
%   RC_FIG_MIXED draws the flow, and the expected plume after ten years from the Monte
%   Carlo solution, from the equation of the mean and from the mean recharge.

    P = rc_paths();
    c = rc_colors();
    D = load(fullfile(P.res, 'e6_mixed.mat'));
    R = D.R;
    S = rc_synthetic();
    nx = numel(D.x);
    ny = numel(D.y);
    q = 2;
    w = 7.1;
    h = w / 2;
    x0 = [1.3 9.8];
    y0 = [5.88 1.15];

    f = rc_fig_new(19, 10.4);
    mx = max([D.mc(:, q); D.ex(:, q); D.mi(:, q)]);
    F = {D.hm, D.mc(:, q), D.ex(:, q), D.mi(:, q)};
    nm = {'Mean head and flow lines', sprintf('Expected concentration, %d realizations', ...
        R.nr), 'Exact equation of the mean', 'Mean recharge'};

    for k = 1:4
        a = rc_axes_cm(f, [x0(2 - mod(k, 2)) y0(ceil(k / 2)) w h]);
        [X, Y, Z] = rc_field(D.x, D.y, F{k}, S.Lx, S.Ly, 5);

        if k == 1
            imagesc(a, X(1, :), Y(:, 1), Z);
            colormap(a, rc_rainbow(256));
            clim(a, [0 ceil(max(D.hm) / 5) * 5]);
            [C, u] = contour(a, X, Y, Z, 5:5:30, 'Color', c.ink, 'LineWidth', 0.45);
            clabel(C, u, 'FontSize', 8.25, 'Color', c.ink, 'LabelSpacing', 200);

            H = reshape(D.hm, ny, nx);
            [gx, gy] = gradient(H, S.d);
            T = reshape(S.T, ny, nx);
            [Xf, Yf, U] = rc_field(D.x, D.y, -T .* gx, S.Lx, S.Ly, 5);
            [~, ~, V] = rc_field(D.x, D.y, -T .* gy, S.Lx, S.Ly, 5);
            t = (0:45:315)';

            sx = [1985 * ones(8, 1); 15 * ones(4, 1); R.well_xy(1) + 40 * cosd(t)];
            sy = [(60:125:935)'; (560:125:935)'; R.well_xy(2) + 40 * sind(t)];
            L = stream2(Xf, Yf, -U, -V, sx, sy, [0.2 20000]);

            for i = 1:numel(L)
                p = flipud(L{i});
                if size(p, 1) > 20
                    plot(a, p(:, 1), p(:, 2), 'w-', 'LineWidth', 0.7);
                    rc_arrows(a, p, 45, 0.6, 'FaceColor', 'w');
                end
            end

            uistack(u, 'top');

            cb = rc_colorbar(a, [x0(1) + w + 0.25 y0(1) 0.22 h], '');
            cb.Ticks = 0:10:30;
            text(a, w + 0.36, h + 0.13, 'm', 'Units', 'centimeters', 'FontSize', 9.35, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        else
            imagesc(a, X(1, :), Y(:, 1), max(Z, 0));
            colormap(a, rc_plume_map(256));
            clim(a, [0 mx]);
            contour(a, X, Y, Z, [0.1 0.3 0.5 0.7 0.9] * mx, 'Color', c.ink, 'LineWidth', 0.45);
        end

        plot(a, [0 0], [500 1000], '-', 'Color', c.water, 'LineWidth', 4.5);
        plot(a, [2000 2000], [0 1000], '-', 'Color', c.water, 'LineWidth', 4.5);
        plot(a, R.well_xy(1), R.well_xy(2), 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'w', ...
            'MarkerEdgeColor', 'k', 'LineWidth', 1);

        set(a, 'XTick', 0:500:2000, 'YTick', 0:250:1000);
        rc_frame(a, [0 S.Lx], [0 S.Ly]);
        if mod(k, 2)
            ylabel(a, 'y (m)');
        else
            set(a, 'YTickLabel', []);
        end
        if k > 2, xlabel(a, 'x (m)'); end

        if k > 1
            text(a, 60, 900, 'river', 'FontSize', 9.35, 'Color', c.water);
            text(a, 1935, 900, 'river', 'FontSize', 9.35, 'Color', c.water, ...
                'HorizontalAlignment', 'right');
            text(a, R.well_xy(1) - 45, R.well_xy(2) + 15, 'well', 'FontSize', 9.35, ...
                'HorizontalAlignment', 'right');
        end

        rc_panel(a, char(96 + k), nm{k});
        if k == 4, last = a; end
    end

    rc_colorbar(last, [17.4 y0(2) 0.3 y0(1) + h - y0(2)], 'Concentration C/C_0');
    rc_fig_save(f, 'Fig_07');
end
