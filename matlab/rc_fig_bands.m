function rc_fig_bands()
%RC_FIG_BANDS  Fig. 6, distribution of the concentration at three cells.
%   RC_FIG_BANDS compares the percentiles of the Monte Carlo solution of the test aquifer
%   with those of one run read with the rain clock.

    P = rc_paths();
    c = rc_colors();
    D = load(fullfile(P.res, 'e1_det.mat'));
    B = {D.B1, D.B2};
    x = [713 1013 1513];
    st = {'S = 0.001', 'S = 0.1'};
    f = rc_fig_new(19, 11.0);

    for r = 1:2
        for i = 1:3
            a = rc_axes_cm(f, [1.3 + (i - 1) * 6.25, 6.0 - (r - 1) * 4.85, 4.8, 3.7]);
            b = B{r};
            t = b.t(:)';
            q = @(z, j) reshape(z(i, :, j), 1, []);

            h1 = fill(a, [t fliplr(t)], [q(b.mc, 1) fliplr(q(b.mc, 3))], c.band, ...
                'EdgeColor', c.light, 'LineWidth', 0.5);
            h2 = plot(a, t, q(b.mc, 2), '-', 'Color', c.light, 'LineWidth', 3.2);

            h3 = plot(a, t, q(b.one, 2), '-', 'Color', c.blue, 'LineWidth', 1.4);
            h5 = plot(a, t, q(b.one, 1), '-', 'Color', c.blue, 'LineWidth', 0.8);
            plot(a, t, q(b.one, 3), '-', 'Color', c.blue, 'LineWidth', 0.8);
            h4 = plot(a, t, b.steady(i, :), '--', 'Color', c.orange, 'LineWidth', 1.3);

            z = 1.08 * max([q(B{1}.mc, 3) q(B{2}.mc, 3) q(B{1}.one, 3) q(B{2}.one, 3) ...
                B{1}.steady(i, :)]);
            xlim(a, [0 15]);
            ylim(a, [0 z]);
            set(a, 'YGrid', 'on', 'XTick', 0:5:15);
            a.YAxis.Exponent = 0;
            if i == 3, a.YTick = 0:0.002:0.006; end
            rc_panel(a, char(96 + (r - 1) * 3 + i), sprintf('x = %d m, %s', x(i), st{r}));

            if i == 1, ylabel(a, 'Concentration C/C_0'); end
            if r == 2, xlabel(a, 'Time (yr)'); end

            if r == 1 && i == 1
                g = rc_legend(a, [h1 h2 h5 h3 h4], {'Monte Carlo, 5 to 95%', 'median', ...
                    'one run with the clock, 5 and 95%', 'median', 'mean recharge'}, ...
                    'Orientation', 'horizontal');
            end
        end
    end

    g.Units = 'centimeters';
    g.Position = [1.3 10.55 17.3 0.4];
    rc_fig_save(f, 'Fig_06');
end
