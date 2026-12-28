function [X, Y, Z] = rc_field(x, y, z, Lx, Ly, r)
%RC_FIELD  Cell values on a finer grid for smooth maps.
%   [X, Y, Z] = RC_FIELD(X, Y, Z, LX, LY, R) takes the values Z at the centres X, Y of a
%   rectangle LX x LY to a grid R times finer that reaches its edges.

    nx = numel(x);
    ny = numel(y);
    z = reshape(z, ny, nx);
    z = z([1 1:ny ny], [1 1:nx nx]);

    F = griddedInterpolant({[0; y(:); Ly], [0; x(:); Lx]}, z, 'makima');
    d = x(2) - x(1);

    xq = linspace(0, Lx, round(Lx / d) * r + 1);
    yq = linspace(0, Ly, round(Ly / d) * r + 1);
    Z = F({yq, xq});
    [X, Y] = meshgrid(xq, yq);
end
