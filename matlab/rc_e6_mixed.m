function R = rc_e6_mixed(nr, years)
%RC_E6_MIXED  Test aquifer with a river and a well.
%   R = RC_E6_MIXED(NR, YEARS) adds a steady part to the flow: a river seeps at a constant
%   rate through the northern half of the upstream edge, and a well pumps at a constant
%   rate. The Monte Carlo solution of the transient equations (NR realizations, YEARS
%   years) is compared with the equation of the mean, with the rain dispersion of the part
%   of the flow that follows the rain, with that of the whole flow, and with the mean
%   recharge. A second Monte Carlo with the same rain, in which every event passes at
%   once, separates the sampling error from the error of the assumptions. Writes
%   results/e6_mixed.mat and .json.

    P = rc_paths();
    S = rc_synthetic();
    G = S.G;
    yr = 365.25;
    sto = 1e-3;
    T = [5 years] * yr;
    T = round(T);

    w = zeros(S.n, 1);
    riv = S.X < S.d & S.Y > S.Ly / 2;
    R.river = 1500;   % seepage of the river, m3/d
    R.well = 600;     % pumping rate of the well, m3/d
    w(riv) = R.river / nnz(riv);
    [~, iw] = min((S.X - 1212.5).^2 + (S.Y - 337.5).^2);
    w(iw) = w(iw) - R.well;
    R.well_xy = [S.X(iw) S.Y(iw)];

    h0 = G.A \ w;
    Q0 = G.Tf .* (G.D' * h0);
    Qr = S.Qbar;
    Qm = Q0 + Qr;
    hm = h0 + S.hbar;

    if min(h0(G.ib)) <= 0
        error('rc:e6', 'the well draws water from the outlet');
    end
    V = S.V + sto * S.d^2 * hm;
    wp = max(w, 0);
    ev = 0.5 * S.theta * S.rbar * S.d^2;
    Gs = G;
    Gs.src = wp;
    [L0, g0] = rc_transport(Gs, Q0, 1, V, S.al, S.d, 0);
    [LR, gR] = rc_transport(G, Qr, S.rbar, V + ev, S.al, S.d, 0);
    [L2, g2] = rc_transport(G, Qr, S.rbar, V + 2 * ev, S.al, S.d, 0);
    Gm = G;
    Gm.src = S.rbar * G.src + wp;
    [Lm, gm] = rc_transport(Gm, Qm, 1, V, S.al, S.d, 0);
    R.recharge = S.rbar * sum(G.src);
    R.outflow = sum(G.cb .* hm(G.ib));

    % share and direction of the flow that follows the rain, on the faces of the plume region
    [vm, vr, an] = cellflow(G, S, Qm, Qr);
    z = S.X > 200 & S.X < 1800;
    q = @(x) rc_quantile(x(z), [0.05 0.5 0.95]);
    R.share_q = q(vr ./ vm);
    R.angle_q = q(an);

    err = @(c, ref) sum(abs(c - ref)) / sum(ref);
    t0 = tic;
    ex = rc_closed_mean(L0, g0, LR, gR, S.lam, S.C0, T, 1);
    R.sec_closed = toc(t0);

    S2 = S;
    S2.Qbar = Qr;
    Dr = rc_tensor(S2, S.theta, V + ev);
    S2.Qbar = Qm;
    Da = rc_tensor(S2, S.theta, V + ev);

    n5 = round(T / 5);
    dr = zeros(S.n, 2);
    da = dr;
    mi = dr;

    for k = 1:2
        dr(:, k) = rc_implicit(L0 + L2 + Dr, g0 + g2, S.C0, T(k) / n5(k), n5(k), 'cn');
        da(:, k) = rc_implicit(L0 + L2 + Da, g0 + g2, S.C0, T(k) / n5(k), n5(k), 'cn');
        mi(:, k) = rc_implicit(Lm, gm, S.C0, T(k) / n5(k), n5(k), 'cn');
    end
    rng(P.seed + 2, 'twister');
    G.w = w;
    t0 = tic;
    M = rc_mc(G, S.V, sto, S.al, S.d, S.C0, 0, rc_storms(S.lam, S.rbar, 1, nr), 1, T(2), ...
        nr, T, hm, iw, 30);
    R.sec_mc = toc(t0);

    rng(P.seed + 2, 'twister');
    t0 = tic;
    Jm = rc_jump_mc(L0, g0, LR, gR, S.C0, rc_storms(S.lam, S.rbar, 1, nr), S.rbar, T(2), nr, T);
    R.sec_jump = toc(t0);

    X = {ex, dr, da, mi};
    nm = {'closed', 'tensor_rain', 'tensor_all', 'mean_input'};

    for k = 1:2
        mc = M.mean(:, k);
        se = sqrt(max(M.sq(:, k) - mc.^2, 0) / nr);
        R.floor(k) = sqrt(2 / pi) * sum(se) / sum(mc);

        for j = 1:4
            R.(['err_' nm{j}])(k) = err(X{j}(:, k), mc);
            R.([nm{j} '_vs_closed'])(k) = err(X{j}(:, k), ex(:, k));
            R.spread(k, j, :) = plumesize(X{j}(:, k), S);
        end

        R.spread_mc(k, :) = plumesize(mc, S);
        R.err_same(k) = err(Jm(:, k), mc);
        R.sampling(k) = err(Jm(:, k), ex(:, k));
    end

    % part of the solute still in the aquifer: Monte Carlo, equation, mean recharge
    R.left = [sum(M.mean, 1); sum(ex, 1); sum(mi, 1)] / sum(S.C0);

    R.nr = nr;
    R.T_yr = T / yr;
    R.theta_d = S.theta;
    F = struct('mc', M.mean, 'ex', ex, 'dr', dr, 'da', da, 'mi', mi, 'h0', h0, 'hm', hm, ...
        'x', S.x, 'y', S.y, 'R', R);

    save(fullfile(P.res, 'e6_mixed.mat'), '-struct', 'F', '-v7');
    rc_write_json('e6_mixed.json', R);
end

function [vm, vr, an] = cellflow(G, S, Qm, Qr)
% flow at the cells from the mean of the opposite faces: size of the whole flow, of the part
% that follows the rain, angle (degrees)

    nfx = S.ny * (S.nx - 1);
    f = @(Q) deal(0.5 * (G.toI(:, 1:nfx) + G.toJ(:, 1:nfx)) * Q(1:nfx), ...
        0.5 * (G.toI(:, nfx + 1:end) + G.toJ(:, nfx + 1:end)) * Q(nfx + 1:end));

    [mx, my] = f(Qm);
    [rx, ry] = f(Qr);
    vm = hypot(mx, my);
    vr = hypot(rx, ry);
    an = acosd(min(max((mx .* rx + my .* ry) ./ (vm .* vr), -1), 1));
end

function r = plumesize(c, S)
% centre and standard deviations of the mass along and across the flow (m)

    w = c / sum(c);
    xm = sum(w .* S.X);
    ym = sum(w .* S.Y);
    r = [xm, ym, sqrt(sum(w .* (S.X - xm).^2)), sqrt(sum(w .* (S.Y - ym).^2))];
end
