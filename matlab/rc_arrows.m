function rc_arrows(a, p, s, at, varargin)
%RC_ARROWS  Arrow heads on a line.
%   RC_ARROWS(A, P, S, AT, ...) draws heads of the length S (data units) on the line P (n
%   x 2) at the shares AT of its length. The other arguments go to PATCH.

    d = [0; cumsum(hypot(diff(p(:, 1)), diff(p(:, 2))))];
    [d, i] = unique(d);
    p = p(i, :);
    if numel(d) < 3 || d(end) < 2 * s, return; end

    for u = at
        q = interp1(d, p, u * d(end));
        b = interp1(d, p, max(u * d(end) - s, 0));
        v = (q - b) / norm(q - b);
        n = [-v(2) v(1)];

        patch(a, [q(1), b(1) + 0.38 * s * n(1), b(1) - 0.38 * s * n(1)], ...
            [q(2), b(2) + 0.38 * s * n(2), b(2) - 0.38 * s * n(2)], 'k', 'EdgeColor', ...
            'none', varargin{:});
    end
end
