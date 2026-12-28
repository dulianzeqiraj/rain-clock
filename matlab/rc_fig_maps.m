function rc_fig_maps()
%RC_FIG_MAPS  Fig. 10, time to the sea and rain dispersivity at Fushe-Kuqe.
%   RC_FIG_MAPS draws both maps with logarithmic colours that cover all values, and the
%   patch of RC_FK_MC.

    P = rc_paths();
    M = rc_fk_flow();
    G = rc_geo(M);
    R = load(fullfile(P.res, 'fk_transport.mat'));
    T = load(fullfile(P.res, 'fk_mc.mat'), 'patch');
    h = 12.2;
    b = [-3 16.9 23.0 53.4];
    w = h * (b(2) - b(1)) / (b(4) - b(3));
    f = rc_fig_new(18, 13.6);
    x = [0.8, 0.8 + w + 0.55];
    y0 = 0.7;

    V = {R.E, 0.5 * R.theta3 * R.vel};
    nm = {'Mean time to the sea', 'Rain dispersivity \theta|v|/2'};
    lm = {log10([0.2 500]), [-1 2]};
    iso = {[5 10 20 50 100 200], [2 5 10 20]};
    tk = {[0.2 0.5 1 2 5 10 20 50 100 200 500], [0.1 0.2 0.5 1 2 5 10 20 50 100]};
    un = {{'Time', '(yr)'}, {'\theta|v|/2', '(m)'}};

    for k = 1:2
        a = rc_axes_cm(f, [x(k) y0 w h]);
        rc_map(a, M, G, b, V{k}, struct('lim', lm{k}, 'log', true, 'iso', iso{k}));
        u = T.patch(1:2);

        if k == 1
            rectangle(a, 'Position', [u - 0.5, 1, 1], 'EdgeColor', 'k', 'LineWidth', 2.2);
            rectangle(a, 'Position', [u - 0.5, 1, 1], 'EdgeColor', 'w', 'LineWidth', 1.1);
            rc_halo(a, u(1), u(2) - 0.95, 'patch', 0.06, 'FontSize', 8.25, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        else
            set(a, 'YTickLabel', []);
        end

        rc_map_wells(a, M, 0.8, 8.25);
        rc_map_marks(a, b, [-1.9 50.4], [11.3 24.0]);
        cb = rc_colorbar(a, [x(k) + w - 1.75, y0 + 1.3, 0.3, 4.2], '');
        cb.Ticks = log10(tk{k});
        cb.TickLabels = compose('%g', tk{k});

        z = axes(f, 'Units', 'centimeters', 'Position', [x(k) + w - 2.6, y0 + 5.5, 2, 1], ...
            'Visible', 'off');
        xlim(z, [0 2]);
        ylim(z, [0 1]);
        text(z, 1, 0.12, un{k}, 'FontSize', 8.8, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom');
        rc_panel(a, char(96 + k), nm{k});
    end

    rc_fig_save(f, 'Fig_10');
end
