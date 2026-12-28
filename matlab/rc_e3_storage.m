function R = rc_e3_storage(nr)
%RC_E3_STORAGE  Effect of storage on the accumulated flow.
%   R = RC_E3_STORAGE(NR) runs the flow of the test aquifer with NR realizations (default
%   1000) for six storage coefficients. The variance of the flow accumulated through three
%   faces, and that of the heads, are compared with the switch-on run. Writes
%   results/e3_storage.mat and .json.

    if nargin < 1, nr = 1000; end
    P = rc_paths();
    S = rc_synthetic();
    G = S.G;
    yr = 365.25;

    sto = [1e-4 1e-3 1e-2 0.03 0.1 0.3];
    dt = 5;
    nt = round(20 * yr / dt);
    xf = S.x(1:end - 1) + S.d / 2;   % faces between the columns
    fx = zeros(1, 3);
    xt = [500 1000 1500];

    for q = 1:3
        [~, i] = min(abs(xf - xt(q)));
        fx(q) = (i - 1) * S.ny + S.ny / 2;
    end

    cl = zeros(1, 3);
    for q = 1:3, [~, cl(q)] = min((S.X - xt(q) - 12.5).^2 + (S.Y - 487.5).^2); end
    I = G.I(fx);
    J = G.J(fx);
    Tf = G.Tf(fx);
    k1 = eigs(G.A / S.d^2, 1, 'smallestabs');
    ck = round((1:20) * yr / dt);
    R.t_yr = ck * dt / yr;
    Qb = S.Qbar(fx);
    hb = S.hbar(cl);

    for a = 1:numel(sto)
        rng(P.seed + 30 + a, 'twister');
        f = rc_storms(S.lam, S.rbar, dt, nr);
        Sd = sto(a) * S.d^2 / dt;
        F = decomposition(Sd * speye(S.n) + G.A, 'chol', 'lower');

        h = repmat(S.hbar, 1, nr);
        cum = zeros(3, nr);
        ik = 1;
        t0 = tic;

        for k = 1:nt
            h = F \ (Sd * h + G.src * f(k));
            cum = cum + Tf .* (h(I, :) - h(J, :)) * dt;

            if ik <= numel(ck) && k == ck(ik)
                R.mc_ratio(:, ik, a) = var(cum, 0, 2) ./ (S.theta * Qb.^2 * k * dt);
                R.mc_mean(:, ik, a) = mean(cum, 2) ./ (Qb * k * dt);
                R.mc_cvh(:, ik, a) = std(h(cl, :), 0, 2) ./ hb;
                ik = ik + 1;
            end
        end

        U = rc_switch_on(G, sto(a), S.rbar, dt, nt, cl, fx);
        for ik = 1:numel(ck)
            k = ck(ik);
            R.th_ratio(:, ik, a) = U.cumQ2(:, k) ./ (Qb.^2 * k * dt);
            R.th_cvh(:, ik, a) = sqrt(S.theta * U.varhc(:, k)) ./ hb;
        end
        R.memory_d(a) = sto(a) / k1;
        R.sec(a) = toc(t0);
        fprintf(['S %.0e memory %.2f d: variance ratio at 20 yr MC %s, switch-on %s; ' ...
            'CV of head MC %s, switch-on %s\n'], sto(a), R.memory_d(a), ...
            mat2str(R.mc_ratio(:, end, a)', 3), mat2str(R.th_ratio(:, end, a)', 3), ...
            mat2str(R.mc_cvh(:, end, a)', 3), mat2str(R.th_cvh(:, end, a)', 3));
    end

    R.sto = sto;
    R.theta_d = S.theta;
    R.x = xt;
    R.nr = nr;
    R.dt = dt;
    R.se_ratio = sqrt(2 / (nr - 1));

    save(fullfile(P.res, 'e3_storage.mat'), '-struct', 'R', '-v7');
    rc_write_json('e3_storage.json', R);
end
