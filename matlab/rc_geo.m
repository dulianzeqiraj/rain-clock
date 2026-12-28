function G = rc_geo(M)
%RC_GEO  Lines and areas for the maps of the site.
%   G = RC_GEO(M) returns them in the local kilometres of the model. The shoreline is that
%   of the GLOBE land mask (30 arc seconds), smoothed for the drawing only. Rivers and
%   canals are those of OpenStreetMap.

    w = warning('off', 'MATLAB:polyshape:repairedBySimplify');
    back = onCleanup(@() warning(w));
    C = M.C;
    Bk = M.m.Bk;
    G.y0 = 24 - M.m.dx / 2;
    G.outline = Bk;
    b = 60;
    A = polyshape(Bk, 'Simplify', true);
    G.aquifer = A;

    G.model = intersect(A, polyshape([-b b b -b], [G.y0 G.y0 b b]));
    Q = fkcl_readnum(fullfile(C.derived, 'shoreline_polyline.csv'));
    p = smoothdata(Q(Q(:, 1) == mode(Q(:, 1)), 2:3), 1, 'gaussian', 37);
    G.coast = p;
    G.sea = polyshape([p(:, 1); -b; -b], [p(:, 2); p(end, 2); p(1, 2)], 'Simplify', true);

    q = Q(Q(:, 1) == 4, 2:3);

    if size(q, 1) > 10
        q = q(1:end - 1, :);
        n = size(q, 1);
        q = smoothdata([q; q; q], 1, 'gaussian', 19);
        G.island = q(n + 1:2 * n, :);
        G.sea = subtract(G.sea, polyshape(G.island));
    else
        G.island = nan(1, 2);
    end

    R = fkcl_readnum(fullfile(C.derived, 'rivers_osm_km.csv'));
    G.rivers = R;
    G.mat = 12;   % number of the Mat River in the file

    % western edge of the outline that is linked to the sea
    m = M.m;
    s = m.sea_idx(m.valid(m.sea_idx));
    y = (min(m.cy(s)) - m.dx / 2:0.05:max(m.cy(s)) + m.dx / 2)';
    x = nan(size(y));

    for k = 1:numel(y)
        i = find((Bk(1:end - 1, 2) - y(k)) .* (Bk(2:end, 2) - y(k)) <= 0 & ...
            Bk(1:end - 1, 2) ~= Bk(2:end, 2));
        if ~isempty(i)
            x(k) = min(Bk(i, 1) + (y(k) - Bk(i, 2)) ./ (Bk(i + 1, 2) - Bk(i, 2)) .* ...
                (Bk(i + 1, 1) - Bk(i, 1)));
        end
    end

    G.outlet = [x y];
    x = -1:0.02:25;
    in = rc_inside(A, x(:), 0 * x(:) + G.y0);
    G.south = [x(in)' 0 * x(in)' + G.y0];
    G.towns = {'Lezhë', 5.68, 52.20; 'Fushë-Kuqe', 3.13, 35.69; 'Laç', 11.14, 35.82; ...
        'Mamurras', 9.97, 30.03; 'Milot', 11.55, 41.11; 'Tirana', 19.48, 1.51};

    G.to_deg = fkcl_readnum(fullfile(C.derived, 'local_km_to_wgs84.csv'));
end
