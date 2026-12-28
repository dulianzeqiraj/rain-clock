function M = rc_fk_net(m, p, o)
%RC_FK_NET  Network of one member of the areal model.
%   M = RC_FK_NET(M, P, O) builds the finite-volume network of the parameter set P on the
%   valid cells of the model M. O is the output of FKCL_MODEL_RUN.

    v = m.valid;
    id = zeros(m.Nc, 1);
    n = nnz(v);
    id(v) = 1:n;

    K = p.eta * m.Kidw .* exp(p.theta(m.zone));
    Kf = 0.5 * (K(m.fI) + K(m.fJ));
    s = m.sea_idx(v(m.sea_idx));
    cs = m.sea_cond(v(m.sea_idx));
    M.G = rc_net(n, id(m.fI), id(m.fJ), Kf, id(s), K(s) .* cs(:), m.area, ones(n, 1));

    M.n = n;
    M.v = v;
    M.id = id;
    M.d = m.dxm;
    M.area = m.area;

    M.cx = m.cx(v);
    M.cy = m.cy(v);
    M.dist = m.dist(v);

    % fresh water above the interface, at least 1 m
    M.B = o.B(v);
    M.Bf = min(max(o.zeta(v) - o.d(v), 1), M.B);
    M.por = 0.25;
    M.eta = p.eta;
    M.rbar = p.R;
    M.V = M.por * p.eta * M.Bf * m.area;   % mobile pore volume of the cell, m3
    M.phi = M.G.A \ (p.R * M.G.src);
    M.Q = M.G.Tf .* (M.G.D' * M.phi);
    M.K = K(v);
end
