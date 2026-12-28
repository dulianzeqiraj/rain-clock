function [X, Y, Z] = rc_grid(M, val, s)
%RC_GRID  Cell values of the site model on a regular grid.
%   [X, Y, Z] = RC_GRID(M, VAL, S) puts the values VAL of the valid cells on a grid of the
%   spacing S (km). Beyond the outline they are continued by the mean of the neighbours,
%   so that a map is smooth up to its edge.

    m = M.m;
    k = 8;
    Z = nan(m.ny + 2 * k, m.nx + 2 * k);
    z = nan(m.ny, m.nx);
    z(m.act(M.v)) = val;
    Z(k + (1:m.ny), k + (1:m.nx)) = z;
    N = [0.7 1 0.7; 1 0 1; 0.7 1 0.7];

    for r = 1:16
        w = ~isnan(Z);
        F = Z;
        F(~w) = 0;
        n = conv2(double(w), N, 'same');
        q = conv2(F, N, 'same') ./ n;
        e = ~w & n > 0;
        Z(e) = q(e);
    end

    Z(isnan(Z)) = mean(val);
    xe = m.xs(1) + m.dx * (-k:m.nx - 1 + k);
    ye = m.ys(1) + m.dx * (-k:m.ny - 1 + k);
    I = griddedInterpolant({ye, xe}, Z, 'makima');

    x = min(M.cx) - 0.5:s:max(M.cx) + 0.5;
    y = min(M.cy) - 0.5:s:max(M.cy) + 0.5;
    Z = I({y, x});
    [X, Y] = meshgrid(x, y);
end
