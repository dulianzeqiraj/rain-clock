function R = rc_fk_transport()
%RC_FK_TRANSPORT  Travel times and rain dispersion at Fushe-Kuqe.
%   R = RC_FK_TRANSPORT() computes the mean time to the sea, the velocities and the rain
%   dispersivity, and predicts the response of wells to a change of the quality of the
%   recharge. Writes results/fk_transport.mat and .json.

    P = rc_paths();
    yr = 365.25;
    M = rc_fk_flow();
    G = M.G;
    F = load(fullfile(P.res, 'fk_rain.mat'));

    al = M.d / 2;   % smallest dispersivity that the 250 m grid carries
    L = rc_transport(G, M.Q, M.rbar, M.V, al, M.d, 1);
    fprintf('phi check %.2e; recharge %.0f L/s\n', norm(M.phi - M.o.phi(M.v)) / norm(M.phi), ...
        M.rbar * sum(G.src) * 1000 / 86400);

    % mean time to the sea of a particle at every cell: the adjoint of the transport matrix in
    % terms of mass
    Lc = spdiags(M.V, 0, M.n, M.n) * L * spdiags(1 ./ M.V, 0, M.n, M.n);
    E = -(Lc' \ ones(M.n, 1)) / yr;
    A = -(L \ ones(M.n, 1)) / yr;   % mean age of the water (depth average)

    % speed at the cells from the face flows
    nI = G.I;
    nJ = G.J;
    ex = (abs(M.cx(nI) - M.cx(nJ)) > 1e-6);
    qx = accumarray([nI(ex); nJ(ex)], ...
        0.5 * [M.Q(ex); M.Q(ex)] .* sign([M.cx(nJ(ex)) - M.cx(nI(ex)); ...
        M.cx(nJ(ex)) - M.cx(nI(ex))]), [M.n 1]);

    ey = ~ex;
    qy = accumarray([nI(ey); nJ(ey)], ...
        0.5 * [M.Q(ey); M.Q(ey)] .* sign([M.cy(nJ(ey)) - M.cy(nI(ey)); ...
        M.cy(nJ(ey)) - M.cy(nI(ey))]), [M.n 1]);

    sea = zeros(M.n, 1);
    sea(G.ib) = G.cb .* M.phi(G.ib);
    qx = qx - 0.5 * sea;                                        % outflow to the west
    vel = hypot(qx, qy) / M.d ./ (M.por * M.eta * M.Bf) * yr;   % m/yr
    R = struct('E', E, 'A', A, 'vel', vel, 'qx', qx, 'qy', qy, 'cx', M.cx, 'cy', M.cy, ...
        'dist', M.dist, 'Bf', M.Bf, 'B', M.B, 'phi', M.phi, 'al', al, ...
        'rbar_mm', M.rbar * yr * 1000, 'eta', M.eta, ...
        'recharge_Ls', M.rbar * sum(G.src) * 1000 / 86400);
    R.theta1 = F.R_theta(F.base);
    R.theta3 = F.R_thetaB(F.base, 3);
    q = @(x) rc_quantile(x, [0.05 0.5 0.95]);

    R.E_q = q(E);
    R.A_q = q(A);
    R.vel_q = q(vel);
    R.alphaR1_q = q(0.5 * R.theta1 * vel);
    R.alphaR3_q = q(0.5 * R.theta3 * vel);

    k1 = eigs(spdiags(1 ./ (G.area ./ M.B), 0, M.n, M.n) * G.A, 1, 'smallestabs');
    R.memory_S1_yr = 1 / k1 / yr;   % for S = 1
    fprintf(['time to the sea %s yr; age %s yr; speed %s m/yr; alpha_R %s m; memory/S ' ...
        '%.1f yr\n'], mat2str(R.E_q, 4), mat2str(R.A_q, 4), mat2str(R.vel_q, 4), ...
        mat2str(R.alphaR1_q, 3), R.memory_S1_yr);

    [names, wc] = rc_fk_wells(M);
    R.names = names;
    R.well_dist = M.dist(wc)';
    R.well_age = A(wc)';
    R.well_sea = E(wc)';
    R.well_vel = vel(wc)';
    R.n = M.n;
    R.area_km2 = M.n * M.area / 1e6;

    R.frac_E = [mean(E < 10) mean(E < 20) mean(E < 50) mean(E < 100)];
    R.eta = M.eta;
    R.V_m = rc_quantile(M.V / M.area, [0.05 0.5 0.95]);
    save(fullfile(P.res, 'fk_transport.mat'), '-struct', 'R', '-v7');
    J = rmfield(R, {'E', 'A', 'vel', 'qx', 'qy', 'cx', 'cy', 'dist', 'Bf', 'B', 'phi'});
    rc_write_json('fk_transport.json', J);
end
