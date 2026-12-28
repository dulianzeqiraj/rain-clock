function R = rc_e1_steps()
%RC_E1_STEPS  Error of the implicit schemes against the time step.
%   R = RC_E1_STEPS() repeats the test of RC_E1_DET after 15 years with more time steps,
%   for the curves of Fig. 4. The 16 steps of RC_E1_DET are among them and must give the
%   stored errors. Writes results/e1_steps.json.

    P = rc_paths();
    yr = 365.25;
    S = rc_synthetic();
    D = load(fullfile(P.res, 'e1_det.mat'), 'ex');
    M = load(fullfile(P.res, 'e1_mc_S0.001.mat'), 'mean');
    Q = jsondecode(fileread(fullfile(P.res, 'e1_det.json')));

    ev = 0.5 * S.theta * S.rbar * S.d^2;
    [L, g] = rc_transport(S.G, S.Qbar, S.rbar, S.V + 1e-3 * S.d^2 * S.hbar + ev, S.al, S.d, 0);
    err = @(c, r) sum(abs(c - r)) / sum(r);
    m = [300 240 200 175 150 125 100 85 75 67 60 55 50 45 42 40 38 36 35 34 33 32 31 30 29 ...
        28 27 26 25 24 23 22 21 20 18 17 16 15 14 13 12 11 10 9 8 7 6 5 4 3];
    R.step_yr = 15 ./ m;

    for j = 1:numel(m)
        b = rc_implicit(L, g, S.C0, 15 * yr / m(j), m(j));
        c = rc_implicit(L, g, S.C0, 15 * yr / m(j), m(j), 'cn');

        R.be_exact(j) = err(b, D.ex(:, 3));
        R.cn_exact(j) = err(c, D.ex(:, 3));
        R.be_mc(j) = err(b, M.mean(:, 3));
        R.cn_mc(j) = err(c, M.mean(:, 3));
        R.cn_min(j) = min(c);
    end

    [~, i] = ismembertol(Q.step_yr(:), R.step_yr(:), 1e-9);
    d = abs([R.be_exact(i)' - Q.step_be_exact(:); R.cn_exact(i)' - Q.step_cn_exact(:); ...
        R.be_mc(i)' - Q.step_be_mc(:); R.cn_mc(i)' - Q.step_cn_mc(:)]);

    R.largest_difference_to_e1_det = max(d);
    R.stored = i';
    [R.best_exact, k] = min(R.be_exact);
    R.best_exact_yr = R.step_yr(k);
    [R.best_mc, k] = min(R.be_mc);
    R.best_mc_yr = R.step_yr(k);
    R.theta_yr = S.theta / yr;

    fprintf(['steps: largest difference to the stored errors %.1e; best step %.3f yr ' ...
        '(%.2f%%) against the exact mean, %.3f yr against the Monte Carlo\n'], max(d), ...
        R.best_exact_yr, 100 * R.best_exact, R.best_mc_yr);
    rc_write_json('e1_steps.json', R);
end
