function rc_isolines(a, X, Y, Z, v, s, P, w)
%RC_ISOLINES  Isolines with labels on a map.
%   RC_ISOLINES(A, X, Y, Z, V, S, P, W) draws the levels V of Z with the labels S on a map
%   in km. Pieces shorter than 4 km are left out. Every piece has one label, or two if it
%   is longer than 20 km, in a gap of the line as far as possible from the edge of the
%   polyshape P and from the points W (wells).

    c = rc_colors();
    [bx, by] = boundary(P);
    k = isfinite(bx);
    E = [bx(k) by(k)];

    for i = 1:numel(v)
        C = contourc(X(1, :), Y(:, 1)', Z, v(i) * [1 1]);
        j = 1;
        tx = s{i};
        g = 0.32 + 0.24 * numel(tx);

        while j < size(C, 2)
            n = C(2, j);
            p = C(:, j + (1:n))';
            j = j + n + 1;
            d = [0; cumsum(hypot(diff(p(:, 1)), diff(p(:, 2))))];
            [d, u] = unique(d);
            p = p(u, :);
            L = d(end);
            if L < 4, continue; end

            if L > 20
                r = {0.12:0.02:0.42, 0.58:0.02:0.88};
            else
                r = {0.2:0.02:0.8};
            end
            keep = true(size(d));
            T = zeros(numel(r), 3);

            for m = 1:numel(r)
                q = interp1(d, p, r{m}(:) * L);
                e = min(hypot(q(:, 1) - E(:, 1)', q(:, 2) - E(:, 2)'), [], 2);
                f = min(hypot(q(:, 1) - w(:, 1)', q(:, 2) - w(:, 2)'), [], 2) - 0.6;
                [~, b] = max(min(min(e, f), 2));
                t = r{m}(b) * L;

                h = interp1(d, p, [max(t - g, 0); min(t + g, L)]);
                z = atand(diff(h(:, 2)) / diff(h(:, 1)));
                keep(abs(d - t) < g) = false;
                T(m, :) = [q(b, :) z];
            end

            p(~keep, :) = NaN;
            plot(a, p(:, 1), p(:, 2), '-', 'Color', c.ink, 'LineWidth', 0.5);
            for m = 1:size(T, 1)
                text(a, T(m, 1), T(m, 2), tx, 'Rotation', T(m, 3), 'FontSize', 8.25, ...
                    'Color', 'k', 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'middle');
            end
        end
    end
end
