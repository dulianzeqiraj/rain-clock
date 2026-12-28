function p = rc_fk_upstream(x, y, yrs)
%RC_FK_UPSTREAM  Where the water of a point was some years before.
%   P = RC_FK_UPSTREAM(X, Y, YRS) goes back YRS years from the point (X, Y), in km,
%   through the steady mean flow of the Fushe-Kuqe model. The steps are midpoint steps of
%   a quarter of a year; the velocities of the cells are interpolated linearly. Reads
%   results/fk_transport.mat.

    P = rc_paths();
    F = load(fullfile(P.res, 'fk_transport.mat'), 'cx', 'cy', 'qx', 'qy', 'vel');
    u = F.vel ./ hypot(F.qx, F.qy) / 1000;
    fx = scatteredInterpolant(F.cx, F.cy, u .* F.qx, 'linear', 'nearest');
    fy = scatteredInterpolant(F.cx, F.cy, u .* F.qy, 'linear', 'nearest');
    v = @(p) [fx(p(1), p(2)), fy(p(1), p(2))];
    h = 0.25;
    p = [x y];
    for k = 1:round(yrs / h), p = p - h * v(p - 0.5 * h * v(p)); end
end
