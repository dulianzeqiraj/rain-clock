function in = rc_inside(P, x, y)
%RC_INSIDE  Points inside a polyshape.
%   IN = RC_INSIDE(P, X, Y) is true for the points (X, Y) inside P. The points are taken
%   by their y, so that a large grid needs little memory.

    [bx, by] = boundary(P);
    k = find(~isnan(bx(1:end - 1)) & ~isnan(bx(2:end)));
    x1 = bx(k);
    y1 = by(k);
    x2 = bx(k + 1);
    y2 = by(k + 1);

    in = false(size(x));
    [u, ~, g] = unique(y(:));
    [~, s] = sort(g);
    n = accumarray(g, 1);
    e = cumsum(n);

    for i = 1:numel(u)
        c = (y1 <= u(i)) ~= (y2 <= u(i));
        if ~any(c), continue; end
        q = x1(c) + (u(i) - y1(c)) ./ (y2(c) - y1(c)) .* (x2(c) - x1(c));
        j = s(e(i) - n(i) + 1:e(i));
        in(j) = mod(sum(q(:)' < reshape(x(j), [], 1), 2), 2) == 1;
    end
end
