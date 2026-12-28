function R = rc_fk_check()
%RC_FK_CHECK  Numbers of the site model that the text quotes.
%   R = RC_FK_CHECK() computes what the other functions do not store: the link to the sea,
%   the transmissivity, the heads, and the travel times with half the conductivity. Writes
%   results/fk_check.json.

    P = rc_paths();
    M = rc_fk_flow();
    m = M.m;
    T = load(fullfile(P.res, 'fk_transport.mat'), 'E', 'vel', 'theta3');
    s = m.sea_idx(m.valid(m.sea_idx));
    g = m.gap_row(m.iy(s));
    pq = [0.05 0.5 0.95];

    R.outlet_cells = numel(s);
    R.outlet_km = numel(s) * m.dx;
    R.gap_median_km = median(g);
    R.gap_max_km = max(g);
    R.gap_zero_share = mean(g == 0);
    R.head_q = rc_quantile(M.o.h(M.v), pq);
    R.K_q = rc_quantile(M.K, pq);

    % central part: between Patok and the Mat, 2 to 8 km from the shore
    c = M.cy > 33 & M.cy < 40 & M.dist > 2 & M.dist < 8;
    R.central_cells = nnz(c);
    R.T_q = rc_quantile(M.K .* M.Bf, pq);

    % largest rain dispersivity and its distance from the cells that drain to the sea
    A = 0.5 * T.theta3 * T.vel;
    [R.alphaR3_max, k] = max(A);
    R.alphaR3_max_km = min(hypot(M.cx(k) - m.cx(m.sea_idx), M.cy(k) - m.cy(m.sea_idx)));
    R.recharge_Ls = M.rbar * sum(M.G.src) * 1000 / 86400;
    R.well_fields_Ls = 720 + 625;
    u = [1 0.5];

    for k = 1:numel(u)
        p = M.p;
        p.theta = p.theta + log(u(k));
        o = fkcl_model_run(m, p);
        N = rc_fk_net(m, p, o);
        [E, v] = seatimes(N);
        if k == 1
            R.check = [max(abs(E - T.E) ./ T.E) max(abs(v - T.vel) ./ T.vel)];
        end

        R.factor(k) = u(k);
        R.E(k, :) = rc_quantile(E, pq);
        R.vel(k, :) = rc_quantile(v, pq);
        R.T_central(k, :) = rc_quantile(N.K(c) .* N.Bf(c), pq);
        R.within_20yr(k) = mean(E < 20);
    end

    disp(jsonencode(R));
    rc_write_json('fk_check.json', R);
end

function [E, vel] = seatimes(M)
% mean time to the sea and speed as in rc_fk_transport

    yr = 365.25;
    G = M.G;
    L = rc_transport(G, M.Q, M.rbar, M.V, M.d / 2, M.d, 1);
    D = spdiags(M.V, 0, M.n, M.n);
    E = -((D * L / D)' \ ones(M.n, 1)) / yr;
    I = G.I;
    J = G.J;
    e = abs(M.cx(I) - M.cx(J)) > 1e-6;

    qx = accumarray([I(e); J(e)], 0.5 * [M.Q(e); M.Q(e)] .* sign([M.cx(J(e)) - M.cx(I(e)); ...
        M.cx(J(e)) - M.cx(I(e))]), [M.n 1]);
    e = ~e;
    qy = accumarray([I(e); J(e)], 0.5 * [M.Q(e); M.Q(e)] .* sign([M.cy(J(e)) - M.cy(I(e)); ...
        M.cy(J(e)) - M.cy(I(e))]), [M.n 1]);

    s = zeros(M.n, 1);
    s(G.ib) = G.cb .* M.phi(G.ib);
    vel = hypot(qx - 0.5 * s, qy) / M.d ./ (M.por * M.eta * M.Bf) * yr;
end
