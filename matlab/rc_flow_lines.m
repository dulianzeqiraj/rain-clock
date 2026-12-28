function L = rc_flow_lines(M, G, n)
%RC_FLOW_LINES  Flow lines of the site model.
%   L = RC_FLOW_LINES(M, G, N) traces N lines back from the outlet to the divide. Every
%   line ends in the middle of one of N equal parts of the outflow, so lines close to each
%   other mean a strong flow.

    R = load(fullfile(rc_paths().res, 'fk_transport.mat'), 'qx', 'qy');
    [X, Y, U] = rc_grid(M, R.qx, 0.1);
    [~, ~, V] = rc_grid(M, R.qy, 0.1);
    s = hypot(U, V) + eps;

    [y, i] = sort(M.cy(M.G.ib));
    q = M.G.cb .* M.phi(M.G.ib);
    q = q(i);
    x = M.cx(M.G.ib);
    x = x(i);
    u = (cumsum(q) - q / 2) / sum(q);
    t = ((1:n) - 0.5) / n;
    ys = interp1(u, y, t, 'linear', 'extrap');
    xs = interp1(u, x, t, 'linear', 'extrap');

    S = stream2(X, Y, -U ./ s, -V ./ s, xs, ys, [0.4 8000]);
    L = cell(1, numel(S));

    for k = 1:numel(S)
        p = S{k};
        p = p(all(isfinite(p), 2), :);
        if isempty(p), continue; end
        in = rc_inside(G.model, p(:, 1), p(:, 2));
        j = find(~in & (1:numel(in))' > 10, 1);
        if ~isempty(j), p = p(1:j - 1, :); end
        if size(p, 1) > 10, L{k} = flipud(p); end
    end

    L = L(~cellfun(@isempty, L));
end
