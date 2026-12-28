function R = rc_fk_bands()
%RC_FK_BANDS  Concentration bands at the wells of Fushe-Kuqe from one run.
%   R = RC_FK_BANDS() reads the steady run with a Gamma clock of the variance f^2*theta*t,
%   where f is the share of the flow that follows the rain, and also with the clock of the
%   record of 1981-2025. Reads results/fk_mc.mat; writes results/fk_bands.mat and .json.

    P = rc_paths();
    T = load(fullfile(P.res, 'fk_mc.mat'));
    F = load(fullfile(P.res, 'fk_rain.mat'));

    f = [1 0.5 0.25];
    R.f = f;
    R.names = T.names;
    R.dist = T.dist;
    R.theta = T.theta;
    tt = [1:9, 10:2:T.years];
    R.t = tt;
    s = T.s;

    for a = 1:2
        Cs = T.steady{a};
        nw = size(Cs, 1);

        for q = 1:3
            Q = zeros(nw, numel(tt), 3);
            m = zeros(nw, numel(tt));
            sd = m;
            for j = 1:numel(tt)
                v = f(q)^2 * T.theta * tt(j);
                Q(:, j, :) = rc_clock_quantiles(s, Cs, tt(j), v, [0.05 0.5 0.95]);
                [m(:, j), sd(:, j)] = rc_gamma_mean(s, Cs, tt(j), v);
            end
            R.q{a, q} = Q;
            R.m{a, q} = m;
            R.sd{a, q} = sd;
        end
    end

    % variance of the clock at the wells with the delay and the water of the storage, one
    % switch-on run for each storage coefficient
    M = rc_fk_flow();
    yr = 365.25;
    ty = 1:T.years;
    nw = numel(T.names);
    vl = zeros(nw, T.years, numel(T.sto));

    for b = 1:numel(T.sto)
        v = rc_lag_variance(M.G, T.sto(b) ./ M.B, M.rbar, T.theta * yr, ty * yr, ...
            M.V ./ M.G.area) / yr^2;
        vl(:, :, b) = v(T.cell, :);
    end

    R.var_ratio_100 = squeeze(vl(:, end, :))' / (T.theta * T.years);

    % distance between the Monte Carlo and the one-run statistics, averaged over the years, in
    % units of the largest value
    for a = 1:2
        % the run with the mean recharge, year by year
        Z = interp1(s, T.steady{a}', 1:T.years)';

        for b = 1:numel(T.sto)
            top = max(T.mc_mean{a, b}, [], 2);
            ok = top > 0.02;
            R.wells_ok{a, b} = ok';
            R.n_ok(a, b) = nnz(ok);
            R.top{a, b} = top';

            % maps of the expected concentration after 20, 50 and 100 years
            for k = 1:numel(T.keep_yr)
                mc = T.map_mean{a, b}(:, k);
                R.err_map(a, b, k) = sum(abs(mc - T.map_one{a}(:, k))) / sum(mc);
                R.err_map_steady(a, b, k) = sum(abs(mc - T.map_steady{a}(:, k))) / sum(mc);
            end
            R.err_mean(a, b) = ...
                mean(mean(abs(T.mc_mean{a, b}(ok, :) - T.one_mean{a}(ok, :)), 2) ./ top(ok));
            R.err_meaninput(a, b) = ...
                mean(mean(abs(T.mc_mean{a, b}(ok, :) - Z(ok, :)), 2) ./ top(ok));
            R.sd_ratio(a, b) = sum(sum(T.one_sd{a}(ok, :))) / sum(sum(T.mc_sd{a, b}(ok, :)));

            X = zeros(nw, T.years);
            for j = 1:T.years
                X(:, j) = mean(interp1(s, T.steady{a}', T.mc_clock{b}(j, :)), 1)';
            end   % the same rain

            R.err_same(a, b) = mean(mean(abs(T.mc_mean{a, b}(ok, :) - X(ok, :)), 2) ./ top(ok));
            R.err_q(a, b) = ...
                mean(mean(mean(abs(T.mc_q{a, b}(ok, :, [1 3]) - T.one_q{a}(ok, :, [1 3])), ...
                3), 2) ./ top(ok));
            q3 = zeros(nw, T.years, 3);
            m3 = zeros(nw, T.years);
            s3 = m3;   % the same with the variance vl

            for i = 1:nw
                for j = ty
                    v = max(vl(i, j, b), 1e-6);
                    q3(i, j, :) = rc_clock_quantiles(s, T.steady{a}(i, :), j, v, ...
                        [0.05 0.5 0.95]);
                    [m3(i, j), s3(i, j)] = rc_gamma_mean(s, T.steady{a}(i, :), j, v);
                end
            end

            R.sd_ratio_lag(a, b) = sum(sum(s3(ok, :))) / sum(sum(T.mc_sd{a, b}(ok, :)));
            R.err_mean_lag(a, b) = ...
                mean(mean(abs(T.mc_mean{a, b}(ok, :) - m3(ok, :)), 2) ./ top(ok));
            R.err_q_lag(a, b) = ...
                mean(mean(mean(abs(T.mc_q{a, b}(ok, :, [1 3]) - q3(ok, :, [1 3])), ...
                3), 2) ./ top(ok));
        end
    end

    % the patch at its well after 20 years: 5 and 95% of the Monte Carlo solution and of the one
    % run, and the value of the mean recharge
    i0 = strcmp(T.names, T.patch_well);
    R.ex_yr = 20;
    R.ex_mc = squeeze(T.mc_q{2, 1}(i0, R.ex_yr, [1 3]))';
    R.ex_one = squeeze(T.one_q{2}(i0, R.ex_yr, [1 3]))';
    R.ex_steady = Z(i0, R.ex_yr);

    R.mc_se = 1 / sqrt(2 * T.nr);
    R.clock_mean = T.clock_mean;
    R.clock_var = T.clock_var;
    R.clock_var_law = T.theta * T.years;
    R.nr = T.nr;
    R.years = T.years;
    R.sto = T.sto;
    R.patch = T.patch;
    R.patch_well = T.patch_well;
    R.patch_yr = T.patch_yr;
    R.keep_yr = T.keep_yr;

    R.sec_mc = T.sec_mc;
    R.sec_steady = T.sec_steady;

    % time at which the response to the diffuse change reaches one half, and its spread caused
    % by the rain
    Cs = T.steady{1};
    for i = 1:size(Cs, 1)
        R.t_half(i) = interp1(Cs(i, :) + (1:numel(s)) * 1e-12, s, 0.5);
    end

    R.t_half_sd = sqrt(R.theta * R.t_half);
    R.record_min = F.clock_min;
    R.record_max = F.clock_max;
    save(fullfile(P.res, 'fk_bands.mat'), '-struct', 'R', '-v7');
    J = rmfield(R, {'q', 'm', 'sd'});
    rc_write_json('fk_bands.json', J);
    disp(J);
end
