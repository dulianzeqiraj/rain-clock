function R = rc_fk_mc(nr, years, stov)
%RC_FK_MC  Wells of Fushe-Kuqe under random recharge.
%   R = RC_FK_MC(NR, YEARS, STOV) runs NR realizations of the transient flow and transport
%   over YEARS years for the storage coefficients STOV, and compares them with one run in
%   the steady mean flow. The recharge factors are whole hydrological years (September to
%   August) of the soil balance, drawn at random with replacement from the 44 years of the
%   record.
%
%   In the case 'diffuse' the recharge carries the concentration 1 from t = 0 on. In the
%   case 'patch' the water of one square kilometre has the concentration 1 at t = 0. The
%   square lies where the water of well P10 was 30 years before in the mean flow
%   (RC_FK_UPSTREAM). Writes results/fk_mc.mat.

    P = rc_paths();
    yr = 365.25;
    M = rc_fk_flow();
    G = M.G;
    F = load(fullfile(P.res, 'fk_rain.mat'));

    al = M.d / 2;
    dt = yr / 12;
    nt = years * 12;
    x = F.R(:, F.base);
    ny = numel(F.years);
    X = reshape(x(9:8 + 12 * (ny - 1)), 12, []);   % months x years
    X = X * 12 / mean(sum(X, 1));
    an = mean(X, 1);
    th = var(an, 1);   % variance time of the resampled years (yr)
    [names, wc] = rc_fk_wells(M);
    up = struct('well', 'P10', 'years', 30);
    c0 = wc(strcmp(names, up.well));
    xy = rc_fk_upstream(M.cx(c0), M.cy(c0), up.years);
    square = abs(M.cx - xy(1)) < 0.5 & abs(M.cy - xy(2)) < 0.5;
    [~, c0] = min((M.cx - xy(1)).^2 + (M.cy - xy(2)).^2);
    R = struct('names', {names}, 'cell', wc, 'dist', M.dist(wc), 'theta', th, 'dt_d', dt, ...
        'nr', nr, 'years', years, 'sto', stov, ...
        'patch', [xy M.dist(c0) nnz(square) * M.area / 1e6], 'patch_well', up.well, ...
        'patch_yr', up.years);
    cs = {'diffuse', 'patch'};
    keep = round([20 50 100] * 12);
    keep = keep(keep <= nt);

    for a = 1:2
        if a == 1
            cin = 1;
            C0 = zeros(M.n, 1);
        else
            cin = 0;
            C0 = double(square);
        end

        [L, g] = rc_transport(G, M.Q, M.rbar, M.V, al, M.d, cin);
        t0 = tic;
        [s, Cs] = rc_steady_run(L, g, C0, 1.6 * years * yr, 0.25 * yr);
        R.sec_steady(a) = toc(t0);
        R.s = s / yr;
        R.steady{a} = Cs(wc, :);

        for k = 1:numel(keep)   % maps: one run read with the clock, and the mean recharge
            tk = keep(k) / 12;
            R.map_one{a}(:, k) = rc_gamma_mean(R.s, Cs, tk, th * tk);
            [~, ks] = min(abs(R.s - tk));
            R.map_steady{a}(:, k) = Cs(:, ks);
        end

        tt = 1:years;
        vt = th * tt;
        R.one_mean{a} = zeros(numel(wc), numel(tt));
        R.one_sd{a} = R.one_mean{a};
        R.one_q{a} = zeros(numel(wc), numel(tt), 3);

        for j = 1:numel(tt)
            [m, sd] = rc_gamma_mean(R.s, Cs(wc, :), tt(j), vt(j));
            R.one_mean{a}(:, j) = m;
            R.one_sd{a}(:, j) = sd;
            R.one_q{a}(:, j, :) = rc_clock_quantiles(R.s, Cs(wc, :), tt(j), vt(j), ...
                [0.05 0.5 0.95]);
        end

        for b = 1:numel(stov)
            rng(P.seed + 60 + b, 'twister');
            yrs = randi(size(X, 2), years, nr);
            Rf = @(k) M.rbar * X(sub2ind(size(X), repmat(mod(k - 1, 12) + 1, 1, nr), ...
                yrs(ceil(k / 12), :)));
            t0 = tic;

            % the water of the mean state is that of the steady reference
            V0 = M.V - stov(b) ./ M.B .* G.area .* M.phi;
            Q = rc_mc(G, V0, stov(b) ./ M.B, al, M.d, C0, cin, Rf, dt, nt, nr, ...
                keep, M.phi, wc, 12);
            C = double(Q.Cobs);
            R.mc_mean{a, b} = mean(C, 3);
            R.mc_sd{a, b} = std(C, 0, 3);
            Z = sort(C, 3);
            R.mc_q{a, b} = cat(3, Z(:, :, max(1, round(0.05 * nr))), ...
                Z(:, :, round(0.5 * nr)), Z(:, :, round(0.95 * nr)));
            R.mc_first{a, b} = C(:, :, 1:min(nr, 20));
            R.mc_clock{b} = Q.cumobs / M.rbar / yr;   % years x realizations
            R.clock_mean(b) = mean(Q.cum) / M.rbar / yr;
            R.clock_var(b) = var(Q.cum) / M.rbar^2 / yr^2;

            R.map_mean{a, b} = Q.mean;
            R.map_sd{a, b} = sqrt(max(Q.sq - Q.mean.^2, 0));
            R.sec_mc(a, b) = toc(t0);
            R.sub(a, b) = Q.nsub / nt;

            fprintf(['%s, S = %g: %.0f s, %.2f substeps; clock %.2f yr, variance %.2f ' ...
                '(theta t %.2f)\n'], cs{a}, stov(b), R.sec_mc(a, b), R.sub(a, b), ...
                R.clock_mean(b), R.clock_var(b), th * years);
        end
    end

    R.keep_yr = keep / 12;
    R.cx = M.cx;
    R.cy = M.cy;
    save(fullfile(P.res, 'fk_mc.mat'), '-struct', 'R', '-v7');
end
