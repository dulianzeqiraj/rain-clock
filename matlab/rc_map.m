function rc_map(a, M, G, box, val, o)
%RC_MAP  Map of the model area.
%   RC_MAP(A, M, G, BOX, VAL, O) draws sea, land and the values VAL of the valid cells
%   into the axes A, with a smooth edge at the outline of the aquifer. BOX = [x0 x1 y0 y1]
%   is the frame in km. Fields of O: lim (limits of the colours), log (true: VAL is
%   log10), iso (levels of the isolines), lab (their labels), lines (cell array of flow
%   lines).

    c = rc_colors();
    hold(a, 'on');
    g = @(p, col) plot(a, p, 'FaceColor', col, 'FaceAlpha', 1, 'EdgeColor', 'none');
    F = polyshape(box([1 2 2 1]), box([3 3 4 4]));
    sea = intersect(F, G.sea);
    land = subtract(F, G.sea);

    if isempty(val)
        g(sea, c.sea);
        g(land, c.land);
        g(intersect(F, G.aquifer), [0.985 0.955 0.86]);
        g(intersect(F, G.model), [0.98 0.88 0.58]);
    else
        lg = isfield(o, 'log') && o.log;
        if lg, val = log10(val); end
        [X, Y, Z] = rc_grid(M, val, 0.02);
        imagesc(a, X(1, :), Y(:, 1), Z);
        colormap(a, rc_rainbow(256));
        clim(a, o.lim);

        if isfield(o, 'lines')
            for i = 1:numel(o.lines)
                p = o.lines{i};
                plot(a, p(:, 1), p(:, 2), 'w-', 'LineWidth', 0.8);
                rc_arrows(a, p, 0.75, [0.45 0.85], 'FaceColor', 'w');
            end
        end

        if isfield(o, 'iso')
            [X, Y, Z] = rc_grid(M, val, 0.05);
            Z(~rc_inside(G.model, X, Y)) = NaN;
            v = o.iso;
            if lg, v = log10(v); end

            [~, w] = rc_fk_wells(M);
            rc_isolines(a, X, Y, Z, v, compose('%g', o.iso), G.model, [M.cx(w) M.cy(w)]);
        end

        g(subtract(sea, G.model), c.sea);
        g(subtract(land, G.model), c.land);
    end

    plot(a, G.coast(:, 1), G.coast(:, 2), '-', 'Color', c.water, 'LineWidth', 0.6);
    plot(a, G.island([1:end 1], 1), G.island([1:end 1], 2), '-', 'Color', c.water, ...
        'LineWidth', 0.6);

    if isempty(val)
        for k = unique(G.rivers(:, 1))'
            p = G.rivers(G.rivers(:, 1) == k, 2:3);
            if k == G.mat
                w = 1.5;
            else
                w = 0.45;
            end
            plot(a, p(:, 1), p(:, 2), '-', 'Color', c.water, 'LineWidth', w);
        end

        q = G.outline;
        plot(a, q(:, 1), q(:, 2), '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.7);
    end

    q = G.outline;
    q(q(:, 2) < G.y0, :) = NaN;
    plot(a, q(:, 1), q(:, 2), 'k-', 'LineWidth', 0.9);
    plot(a, G.south(:, 1), G.south(:, 2), '--', 'Color', 'k', 'LineWidth', 0.9);
    plot(a, G.outlet(:, 1), G.outlet(:, 2), '-', 'Color', [0.05 0.25 0.85], 'LineWidth', 2.2);

    mapframe(a, G, box);
end

function mapframe(a, G, box)
% ticks at full minutes of latitude and longitude, frame, north arrow and scale bar

    T = G.to_deg(:, 2:3);
    d = @(k, x, y) T(1, k) + T(2, k) * x + T(3, k) * y + T(4, k) * x.^2 + T(5, k) * x .* ...
        y + T(6, k) * y.^2;

    y = linspace(box(3), box(4), 500);
    v = d(1, box(1), y) * 60;
    if box(4) - box(3) > 40
        s = 10;
    else
        s = 5;
    end
    t = ceil(v(1) / s) * s:s:v(end);
    set(a, 'YTick', interp1(v, y, t), 'YTickLabel', degmin(t, 'N'));
    ytickangle(a, 90);

    x = linspace(box(1), box(2), 500);
    v = d(2, x, box(3)) * 60;
    if box(2) - box(1) > 24
        s = 10;
    else
        s = 5;
    end
    t = ceil(v(1) / s) * s:s:v(end);
    set(a, 'XTick', interp1(v, x, t), 'XTickLabel', degmin(t, 'E'));
    xtickangle(a, 0);

    set(a, 'YDir', 'normal', 'Layer', 'top', 'TickDir', 'out', 'Box', 'off', ...
        'FontSize', 8.8, 'TickLength', [0.01 0.01], 'DataAspectRatio', [1 1 1]);
    xlim(a, box(1:2));
    ylim(a, box(3:4));

    plot(a, box([1 2 2 1 1]), box([3 3 4 4 3]), '-', 'Color', [0.13 0.14 0.16], ...
        'LineWidth', 1.2);
end

function s = degmin(t, h)
% labels in degrees and minutes for the angles T (minutes) with the letter H

    s = arrayfun(@(u) sprintf('%d%s%02d%s%s', floor(u / 60), char(176), round(mod(u, 60)), ...
        char(8242), h), t, 'UniformOutput', false);
end
