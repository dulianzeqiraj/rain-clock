function R = rc_e3_rain()
%RC_E3_RAIN  The sample of rain in the storage test.
%   R = RC_E3_RAIN() draws the rain of RC_E3_STORAGE again with the same random numbers
%   and compares the variance of its totals with theta*rbar^2*t. This separates the
%   scatter of the sample from the effect of the aquifer. Writes results/e3_rain.json.

    P = rc_paths();
    S = rc_synthetic();
    Q = load(fullfile(P.res, 'e3_storage.mat'));
    yr = 365.25;
    nt = round(20 * yr / Q.dt);
    ck = round((1:20) * yr / Q.dt);

    for a = 1:numel(Q.sto)
        rng(P.seed + 30 + a, 'twister');
        f = rc_storms(S.lam, S.rbar, Q.dt, Q.nr);
        cum = zeros(1, Q.nr);
        i = 1;

        for k = 1:nt
            cum = cum + f(k) * Q.dt;
            if i <= numel(ck) && k == ck(i)
                R.rain(a, i) = var(cum) / (S.theta * S.rbar^2 * k * Q.dt);
                i = i + 1;
            end
        end
    end

    R.sto = Q.sto;
    R.t_yr = Q.t_yr;
    R.flow = squeeze(Q.mc_ratio(2, :, :))';
    R.flow_over_run = R.flow ./ squeeze(Q.th_ratio(2, :, :))';
    s = 2:numel(Q.t_yr);

    [m, i] = max(reshape(abs(R.flow_over_run(1:4, s) - 1), [], 1));
    [a, k] = ind2sub([4 numel(s)], i);
    R.largest = m;
    R.largest_S = Q.sto(a);
    R.largest_yr = Q.t_yr(s(k));
    R.largest_flow = R.flow_over_run(a, s(k));
    R.largest_rain = R.rain(a, s(k));

    c = corrcoef(reshape(R.flow_over_run(1:4, 5:end), [], 1), ...
        reshape(R.rain(1:4, 5:end), [], 1));
    R.correlation = c(1, 2);
    fprintf(['largest deviation from the switch-on run after the first year: %.3f at ' ...
        'S = %g, %.1f yr; the rain itself %.3f; correlation %.3f\n'], R.largest_flow, ...
        R.largest_S, R.largest_yr, R.largest_rain, R.correlation);
    rc_write_json('e3_rain.json', R);
end
