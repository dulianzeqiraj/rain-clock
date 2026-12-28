function rc_fig_model()
%RC_FIG_MODEL  Fig. 8, the aquifer of Fushe-Kuqe and its model.
%   RC_FIG_MODEL draws the site with the boundaries of the model, the transmissivity, and
%   the heads with the flow lines of the reference model.

    c = rc_colors();
    M = rc_fk_flow();
    G = rc_geo(M);
    h = 9.3;
    b1 = [-7 21.5 -1.6 54.6];
    b2 = [-3 16.9 23.0 53.4];
    w1 = h * (b1(2) - b1(1)) / (b1(4) - b1(3));
    w2 = h * (b2(2) - b2(1)) / (b2(4) - b2(3));
    f = rc_fig_new(19, 11.75);
    y0 = 1.65;
    x = [0.75, 0.75 + w1 + 0.8, 0.75 + w1 + 0.8 + w2 + 0.3];

    % (a) Aquifer and model area
    a = rc_axes_cm(f, [x(1) y0 w1 h]);
    rc_map(a, M, G, b1, [], struct());
    [~, wc] = rc_fk_wells(M);
    plot(a, M.cx(wc), M.cy(wc), 'o', 'MarkerSize', 2.6, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 0.6);

    for i = 1:size(G.towns, 1)
        p = [G.towns{i, 2:3}];
        plot(a, p(1), p(2), 's', 'MarkerSize', 3.4, 'MarkerFaceColor', 'k', ...
            'MarkerEdgeColor', 'k');
        al = 'left';
        dx = 0.8;
        dy = 0;

        if strcmp(G.towns{i, 1}, 'Tirana')
            al = 'right';
            dx = 0.6;
            dy = -1.7;
        elseif strcmp(G.towns{i, 1}, 'Fushë-Kuqe')
            al = 'right';
            dx = -0.8;
        elseif strcmp(G.towns{i, 1}, 'Milot')
            dy = -0.4;
        end

        nm = strrep(G.towns{i, 1}, 'Fushë-Kuqe', sprintf('Fushë-\nKuqe'));

        rc_halo(a, p(1) + dx, p(2) + dy, nm, 0.12, 'FontSize', 8.25, ...
            'HorizontalAlignment', al, 'VerticalAlignment', 'middle');
    end

    text(a, -4.6, 43.4, 'Adriatic Sea', 'Rotation', 90, 'FontAngle', 'italic', ...
        'Color', c.water, 'HorizontalAlignment', 'center', 'FontSize', 9.35);
    rc_halo(a, 4.6, 42.4, 'Mat', 0.12, 'FontSize', 8.25, 'FontAngle', 'italic', ...
        'Color', c.water, 'HorizontalAlignment', 'center');
    rc_map_marks(a, b1, [19.2 49.2], [13.4 24.5]);
    inset(f, [x(1) + 0.12 y0 + 0.12], c);
    rc_panel(a, 'a', 'Aquifer and model area');

    % (b) Transmissivity
    a = rc_axes_cm(f, [x(2) y0 w2 h]);
    rc_map(a, M, G, b2, M.K .* M.Bf / 1000, struct('lim', [0 16], 'iso', 4:2:14));
    rc_map_wells(a, M, 1, 7.7);
    rc_map_marks(a, b2, [-1.9 50.2], [11.3 24.0]);
    mapbar(a, [x(2) + w2 - 1.25, y0 + 1.05, 0.26, 3.0], ...
        {'Transmissivity', '(10^3 m^2/d)'}, 0:4:16);
    rc_panel(a, 'b', 'Transmissivity');

    % (c) Heads and flow lines
    a = rc_axes_cm(f, [x(3) y0 w2 h]);
    rc_map(a, M, G, b2, M.o.h(M.v), struct('lim', [0 14], 'iso', [1 2 3 4 5 6 8 10 12], ...
        'lines', {rc_flow_lines(M, G, 16)}));
    rc_map_wells(a, M, 1, 0);
    set(a, 'YTickLabel', []);
    mapbar(a, [x(3) + w2 - 1.25, y0 + 1.05, 0.26, 3.0], {'Head', '(m a.s.l.)'}, 0:2:14, ...
        [compose('%d', 0:2:12) {[char(8805) ' 14']}]);
    rc_panel(a, 'c', 'Heads and flow lines');

    mapkey(f, c);
    rc_fig_save(f, 'Fig_08');
end

function mapbar(a, p, s, t, tl)
% colour bar inside the map with its label above it

    cb = rc_colorbar(a, p, '');
    cb.Ticks = t;
    if nargin > 4, cb.TickLabels = tl; end
    f = a.Parent;
    b = axes(f, 'Units', 'centimeters', 'Position', [p(1) - 1 p(2) + p(4) 2.26 1], ...
        'Visible', 'off');
    xlim(b, [0 2.26]);
    ylim(b, [0 1]);
    text(b, 1.18, 0.12, s, 'FontSize', 8.25, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom');
end

function inset(f, p, c)
% position of the site at the Adriatic Sea; coast of the file coastlines.mat of the Mapping
% Toolbox

    a = axes(f, 'Units', 'centimeters', 'Position', [p 1.75 2.0]);
    hold(a, 'on');
    L = load('coastlines');
    lon = L.coastlon;
    lat = L.coastlat;
    k = [0; find(isnan(lat)); numel(lat) + 1];

    set(a, 'Color', c.sea);

    for i = 1:numel(k) - 1
        r = k(i) + 1:k(i + 1) - 1;
        if numel(r) > 2 && any(lat(r) > 36 & lat(r) < 47 & lon(r) > 8 & lon(r) < 26)
            patch(a, lon(r), lat(r), [0.93 0.92 0.88], 'EdgeColor', c.grey, 'LineWidth', 0.4);
        end
    end

    xlim(a, [11.6 22.9]);
    ylim(a, [37.2 46.4]);
    daspect(a, [1 cosd(41.6) 1]);
    plot(a, 19.63, 41.63, 's', 'MarkerSize', 5, 'MarkerEdgeColor', c.orange, ...
        'MarkerFaceColor', c.orange);
    text(a, 14.6, 41.6, 'Italy', 'FontSize', 7.7, 'HorizontalAlignment', 'center');
    rc_halo(a, 22.65, 40.6, 'Albania', 0.12, 'FontSize', 7.7, 'HorizontalAlignment', 'right');
    set(a, 'XTick', [], 'YTick', [], 'Box', 'on', 'Layer', 'top', 'LineWidth', 0.6);
end

function mapkey(f, c)
% legend in one line under the three maps

    a = axes(f, 'Units', 'centimeters', 'Position', [0 0 19 0.95], 'Visible', 'off');
    hold(a, 'on');
    xlim(a, [0 19]);
    ylim(a, [0 0.95]);
    y = 0.42;
    t = {'FontSize', 8.8, 'VerticalAlignment', 'middle'};

    patch(a, 0.75 + [0 0.5 0.5 0], y + [-0.13 -0.13 0.13 0.13], [0.985 0.955 0.86], ...
        'EdgeColor', [0.35 0.35 0.35], 'LineWidth', 0.6);
    text(a, 1.35, y, 'aquifer', t{:});
    patch(a, 2.75 + [0 0.5 0.5 0], y + [-0.13 -0.13 0.13 0.13], [0.98 0.88 0.58], ...
        'EdgeColor', 'k', 'LineWidth', 0.8);
    text(a, 3.35, y, 'model area', t{:});

    plot(a, [5.3 5.85], [y y], '-', 'Color', [0.05 0.25 0.85], 'LineWidth', 2.2);
    text(a, 5.95, y, 'outlet to the sea', t{:});
    plot(a, [8.5 9.05], [y y], 'k-', 'LineWidth', 0.9);
    text(a, 9.15, y, 'no flow', t{:});
    plot(a, [10.6 11.15], [y y], 'k--', 'LineWidth', 0.9);
    text(a, 11.25, y, 'southern limit', t{:});

    plot(a, 13.6, y, 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', ...
        'LineWidth', 0.8);
    text(a, 13.75, y, 'well', t{:});
    plot(a, 14.85, y, 's', 'MarkerSize', 3.4, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
    text(a, 15.0, y, 'town', t{:});
    plot(a, [16.1 16.65], [y y], '-', 'Color', c.water, 'LineWidth', 1.2);
    text(a, 16.75, y, 'river, canal', t{:});
end
