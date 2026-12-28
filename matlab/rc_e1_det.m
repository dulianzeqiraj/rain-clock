function R = rc_e1_det()
%RC_E1_DET  Deterministic predictions against the Monte Carlo solution.
%   R = RC_E1_DET() compares the deterministic inputs of the paper with the mean
%   concentration of RC_E1_MC in the test aquifer. The steady reference holds the water of
%   the mean state, V + S*area*hbar. The predictions that contain the rain add the water
%   of an event on its way, theta*rbar/2 per unit area. The rain dispersion takes twice
%   that depth, because its expansion slows the plume by the same fraction. Distances are
%   sums of absolute differences over the sum of the reference. Writes results/e1_det.mat
%   and .json.

    P = rc_paths();
    S = rc_synthetic();
    yr = 365.25;
    T = [5 10 15] * yr;
    th = S.theta;
    lam = S.lam;
    sto = [1e-3 0.1];

    err = @(c, ref) sum(abs(c - ref)) / sum(ref);
    spread = @(c) plumesize(c, S);
    k1 = eigs(S.G.A / S.d^2, 1, 'smallestabs');

    R.years = T / yr;
    R.theta_d = th;
    R.lambda_per_yr = lam * yr;
    R.memory_d = sto / k1;
    R.sto = sto;

    R.T_range = [min(S.T(:)) max(S.T(:))];
    R.lnT_mean_sd = [mean(log(S.T(:))) std(log(S.T(:)))];
    R.hmax = max(S.hbar);

    for a = 1:2
        M = load(fullfile(P.res, sprintf('e1_mc_S%g.mat', sto(a))));
        V = S.V + sto(a) * S.d^2 * S.hbar;
        ev = 0.5 * th * S.rbar * S.d^2;
        R.event_share = ev / S.V(1);
        [Lm, gm] = rc_transport(S.G, S.Qbar, S.rbar, V, S.al, S.d, 0);
        [L, g] = rc_transport(S.G, S.Qbar, S.rbar, V + ev, S.al, S.d, 0);
        [L2, g2] = rc_transport(S.G, S.Qbar, S.rbar, V + 2 * ev, S.al, S.d, 0);

        t0 = tic;
        [s, Cs] = rc_steady_run(L, g, S.C0, 34 * yr, 5);
        R.sec_steady(a) = toc(t0);
        [~, Cm] = rc_steady_run(Lm, gm, S.C0, 34 * yr, 5);

        t0 = tic;
        [~, lev] = rc_implicit(L, g, S.C0, 1 / lam, 140);
        R.sec_levels(a) = toc(t0);
        [~, al0] = rc_implicit(Lm, gm, S.C0, 1 / lam, 140);

        w = V / S.d^2;
        [vl, vl0] = rc_lag_variance(S.G, sto(a), S.rbar, th, T, w);
        LR = rc_tensor(S, th, V + ev);
        R.column_share(a, :) = rc_quantile(sto(a) * S.hbar ./ w, [0.05 0.5 0.95]);

        ex = zeros(S.n, 3);
        be = ex;
        mi = ex;
        dr = ex;
        ga = ex;
        lg = ex;
        lf = ex;

        for q = 1:3
            mc = M.mean(:, q);
            se = sqrt(max(M.sq(:, q) - mc.^2, 0) / M.nr);
            R.floor(a, q) = sqrt(2 / pi) * sum(se) / sum(mc);

            % exact for exponential events, no storage
            ex(:, q) = rc_poisson_mean(lev, lam * T(q));

            % backward Euler steps of the length theta
            be(:, q) = rc_implicit(L, g, S.C0, th, round(T(q) / th));
            mi(:, q) = Cm(:, round(T(q) / 5) + 1);   % mean recharge

            % rain dispersion
            dr(:, q) = rc_implicit(L2 + LR, g2, S.C0, 5, round(T(q) / 5), 'cn');
            ga(:, q) = rc_gamma_mean(s, Cs, T(q), th * T(q));   % Gamma clock on the steady run

            % the same with the variance of the switch-on run
            lg(:, q) = lagged(s, Cs, T(q), vl(:, q));

            % the same without the growth of the water in the column
            lf(:, q) = lagged(s, Cs, T(q), vl0(:, q));
            X = {ex, be, dr, ga, lg, lf, mi};
            nm = {'exact', 'be', 'tensor', 'gamma', 'lag', 'lag_flow', 'mean_input'};

            for j = 1:7
                R.(['err_' nm{j}])(a, q) = err(X{j}(:, q), mc);
                R.([nm{j} '_vs_exact'])(a, q) = err(X{j}(:, q), ex(:, q));
            end

            % the exact mean without the water of the event
            R.err_dry(a, q) = err(rc_poisson_mean(al0, lam * T(q)), mc);
            e = arrayfun(@(j) err(Cm(:, j), mc), 1:numel(s));
            [R.best_series(a, q), j] = min(e);
            R.best_series_year(a, q) = s(j) / yr;
            e = arrayfun(@(j) err(Cs(:, j), ex(:, q)), 1:numel(s));
            [R.best_series_vs_exact(a, q), j] = min(e);
            R.best_series_vs_exact_year(a, q) = s(j) / yr;
            R.var_ratio(a, q, :) = rc_quantile(vl(:, q) / (th * T(q)), [0.05 0.5 0.95]);

            for f = 1:4
                c = {mc, ex(:, q), be(:, q), mi(:, q)};
                R.spread(a, q, f, :) = spread(c{f});
            end

            R.mass(a, q, :) = [sum(mc), sum(ex(:, q)), sum(be(:, q)), ...
                sum(mi(:, q))] / sum(S.C0);
            R.peak(a, q, :) = [max(mc), max(ex(:, q)), max(be(:, q)), max(mi(:, q)), ...
                max(M.first(:, q))];
        end

        % the whole distribution at the observation cells: Monte Carlo and one run read with the
        % Gamma clock
        o = M.obs;
        tq = M.tobs;
        nq = numel(tq);
        jq = 1:4:nq;
        pq = [0.05 0.5 0.95];
        Z = sort(double(M.Cobs), 3);
        nr = M.nr;

        B.t = tq(jq) / yr;
        B.mc = cat(3, Z(:, jq, max(1, round(0.05 * nr))), Z(:, jq, round(0.5 * nr)), ...
            Z(:, jq, round(0.95 * nr)));
        B.mc_mean = mean(double(M.Cobs(:, jq, :)), 3);
        B.mc_sd = std(double(M.Cobs(:, jq, :)), 0, 3);
        [vo, vo0] = rc_lag_variance(S.G, sto(a), S.rbar, th, B.t * yr, w);

        B.one = zeros(numel(o), numel(jq), 3);
        B.one_mean = zeros(numel(o), numel(jq));
        B.one_sd = B.one_mean;
        B.steady = B.one_mean;

        for i = 1:numel(o)
            for j = 1:numel(jq)
                v = max(vo(o(i), j), 1);
                B.one(i, j, :) = rc_clock_quantiles(s, Cs(o(i), :), B.t(j) * yr, v, pq);
                [B.one_mean(i, j), B.one_sd(i, j)] = ...
                    rc_gamma_mean(s, Cs(o(i), :), B.t(j) * yr, v);
            end

            B.steady(i, :) = interp1(s, Cm(o(i), :), B.t * yr);
            R.q_err(a, i) = mean(mean(abs(B.mc(i, :, [1 3]) - B.one(i, :, [1 3])))) / ...
                max(B.mc_mean(i, :));
            R.sd_ratio(a, i) = sum(B.one_sd(i, :)) / sum(B.mc_sd(i, :));
            R.sd_max(a, i) = max(B.mc_sd(i, :));
            R.mean_max(a, i) = max(B.mc_mean(i, :));

            % the same with the flow alone, and with the flow along the path that ends at the
            % well
            if i < 4
                [u, sh] = rc_path_share(S, sto(a), (V + ev) / S.d^2, S.X(o(i)), S.Y(o(i)), ...
                    B.t(end) * yr + 10);
                R.path_share(a, i) = sh(end);
                [R.q_err_flow(a, i), R.sd_ratio_flow(a, i), R.mean_err_flow(a, i)] = ...
                    wellfit(s, Cs(o(i), :), B, i, vo0(o(i), :), pq);
                [R.q_err_path(a, i), R.sd_ratio_path(a, i), R.mean_err_path(a, i)] = ...
                    wellfit(s, Cs(o(i), :), B, i, ...
                    interp1(u, th * cumtrapz(u, sh.^2), B.t * yr), pq);
                [~, ~, R.mean_err(a, i)] = wellfit(s, Cs(o(i), :), B, i, vo(o(i), :), pq);
            end

            [pk, jp] = max(reshape(double(M.Cobs(i, :, :)), nq, nr), [], 1);
            hp = reshape(double(M.hobs(i, :, :)), nq, nr);
            q = corrcoef(pk, hp(jp + (0:nr - 1) * nq));

            % the simulated 95% curve over the steady peak; peak of a run against the head at
            % that time
            R.over_peak(a, i) = max(B.mc(i, :, 3)) / max(Cs(o(i), :));
            R.peak_head_corr(a, i) = q(1, 2);

            % a series passes the full peak, the mean does not reach it
            R.peak_steady(a, i) = max(Cs(o(i), :));
            R.peak_mean(a, i) = max(mean(double(M.Cobs(i, :, :)), 3));
        end

        if a == 1
            F = struct('S', rmfield(S, {'L', 'g', 'G'}), 'ex', ex, 'be', be, 'mi', mi, 'dr', ...
                dr, 'ga', ga, 'obs', M.obs, 's', s, 'Cobs', Cs(M.obs, :));
            F.B1 = B;

            % a series tuned to the expected concentration of one cell, read at the others
            c = Cs(o(1:3), :);
            x = ex(o(1:3), 2);

            for i = 1:3
                [~, top] = max(c(i, :));
                [~, j] = min(abs(c(i, 1:top) - x(i)));
                R.tuned_year(i) = s(j) / yr;
                R.tuned(i, :) = (c(:, j) ./ x)' - 1;
            end

            % leading eigenvalues of the operator: two different real ones exclude a
            % deterministic series
            ev = eigs(L, 6, 'smallestabs');
            R.eig_re = real(ev)' * yr;
            R.eig_im = imag(ev)' * yr;

            % error of a standard code against its time step, at 15 years
            n15 = [300 150 100 75 60 50 40 30 25 20 15 12 10 6 5 3];
            R.step_yr = 15 ./ n15;
            mc = M.mean(:, 3);
            s15 = Cs(:, round(15 * yr / 5) + 1);

            for j = 1:numel(n15)
                b = rc_implicit(L, g, S.C0, 15 * yr / n15(j), n15(j));
                c = rc_implicit(L, g, S.C0, 15 * yr / n15(j), n15(j), 'cn');

                R.step_be_mc(j) = err(b, mc);
                R.step_be_exact(j) = err(b, ex(:, 3));
                R.step_cn_mc(j) = err(c, mc);
                R.step_cn_exact(j) = err(c, ex(:, 3));

                R.step_cn_min(j) = min(c);
                R.step_be_mean(j) = err(b, s15);
                R.step_cn_mean(j) = err(c, s15);
            end
        else
            F.B2 = B;
        end

        R.nr(a) = M.nr;
        R.sec_mc(a) = M.seconds;
        R.substeps(a) = M.nsub / M.nt;
    end

    save(fullfile(P.res, 'e1_det.mat'), '-struct', 'F', '-v7');
    rc_write_json('e1_det.json', R);
end

function c = lagged(s, Cs, t, v)
% expected concentration with a Gamma clock whose variance V differs from cell to cell: means
% for 25 variances, linear between

    g = linspace(min(v), max(v), 25);
    T = zeros(numel(v), 25);
    for k = 1:25, T(:, k) = rc_gamma_mean(s, Cs, t, max(g(k), 1)); end

    x = (v - g(1)) / (g(2) - g(1));
    i = min(floor(x), 23);
    w = x - i;
    j = (1:numel(v))';
    c = (1 - w) .* T(j + i * numel(v)) + w .* T(j + (i + 1) * numel(v));
end

function [e, r, m] = wellfit(s, c, B, i, v, pq)
% one run read with a Gamma clock of the variances V at the times B.t, against the Monte Carlo
% at the well I: error of the 5 and 95% curves over the largest mean, ratio of the standard
% deviations, error of the mean

    nt = numel(B.t);
    Q = zeros(1, nt, 3);
    mu = zeros(1, nt);
    sd = mu;

    for j = 1:nt
        Q(1, j, :) = rc_clock_quantiles(s, c, B.t(j) * 365.25, max(v(j), 1), pq);
        [mu(j), sd(j)] = rc_gamma_mean(s, c, B.t(j) * 365.25, max(v(j), 1));
    end

    e = mean(mean(abs(B.mc(i, :, [1 3]) - Q(1, :, [1 3])))) / max(B.mc_mean(i, :));
    r = sum(sd) / sum(B.mc_sd(i, :));
    m = sum(abs(mu - B.mc_mean(i, :))) / sum(B.mc_mean(i, :));
end

function r = plumesize(c, S)
% centre along the flow and standard deviations of the mass along and across the flow (m)

    w = c / sum(c);
    xm = sum(w .* S.X);
    ym = sum(w .* S.Y);
    r = [xm, sqrt(sum(w .* (S.X - xm).^2)), sqrt(sum(w .* (S.Y - ym).^2))];
end
