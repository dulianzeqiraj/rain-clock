function F = rc_fk_rain()
%RC_FK_RAIN  Rainfall, recharge and variance time at Fushe-Kuqe, 1981-2025.
%   F = RC_FK_RAIN() takes the monthly precipitation and temperature of the MERRA-2 cell
%   of the site (NASA POWER), the evapotranspiration after Thornthwaite (1948) and a soil
%   store of the capacity WC, whose overflow is the recharge. Writes results/fk_rain.mat
%   and .json.

    P = rc_paths();
    [yr, p, t] = readpower(fullfile(P.data, 'power_monthly_41.65N_19.65E.csv'));
    ny = numel(yr);
    nd = eomday(repmat(yr, 1, 12), repmat(1:12, ny, 1));
    rain = p .* nd;   % mm per month
    pet = thornthwaite(t, nd, 41.65);

    F.years = yr;
    F.rain = rain;
    F.pet = pet;
    F.nd = nd;

    F.P_mean = mean(sum(rain, 2));
    F.P_cv = cv(sum(rain, 2));
    F.PET_mean = mean(sum(pet, 2));

    [F.P_min, i] = min(sum(rain, 2));
    F.P_min_year = yr(i);
    [F.P_max, i] = max(sum(rain, 2));
    F.P_max_year = yr(i);

    caps = [50 100 150 200];
    F.caps = caps;
    v = @(x) reshape(x', [], 1);
    d = v(nd);
    F.month_days = d;
    hy = @(x) sum(reshape(x(9:8 + 12 * (ny - 1)), 12, []), 1)';   % September to August

    for q = 1:numel(caps)
        R = store(v(rain), v(pet), caps(q));
        F.R(:, q) = R;
        F.R_mean(q) = sum(R) / ny;
        F.annual(:, q) = hy(R);

        s = yearstats(hy(R));
        F.R_cv(q) = s.cv;
        F.R_theta(q) = s.theta1;
        F.R_r(q, :) = s.r;
        F.R_thetaB(q, :) = s.thetaB;

        F.R_skew(q) = s.skew;
    end

    F.annualP = hy(v(rain));
    s = yearstats(F.annualP);
    F.P_cv_h = s.cv;
    F.P_theta = s.theta1;
    F.P_r = s.r;
    F.P_thetaB = s.thetaB;

    b = caps == 100;
    F.base = find(b);

    % sampling error of theta from 44 years: bootstrap of the years and of blocks of three years
    rng(P.seed + 5, 'twister');
    x = F.annual(:, b);
    n = numel(x);
    nb = 20000;

    B = x(randi(n, n, nb));
    F.boot_theta = rc_quantile(var(B) ./ mean(B).^2, [0.05 0.5 0.95]);
    F.boot_se = std(var(B) ./ mean(B).^2);
    B = F.annualP(randi(n, n, nb));
    F.boot_theta_P = rc_quantile(var(B) ./ mean(B).^2, [0.05 0.5 0.95]);
    F.boot_se_P = std(var(B) ./ mean(B).^2);

    % the clock of the record: accumulated recharge over its mean rate, less the calendar
    tc = cumsum(d) / 365.25;
    Rb = F.R(:, b);
    F.tc = 1981 + tc;
    F.clock_R = cumsum(Rb) / (sum(Rb) / sum(d)) / 365.25 - tc;
    F.clock_P = cumsum(v(rain)) / (sum(v(rain)) / sum(d)) / 365.25 - tc;

    [F.clock_min, i] = min(F.clock_R);
    F.clock_min_t = F.tc(i);
    [F.clock_max, i] = max(F.clock_R);
    F.clock_max_t = F.tc(i);

    [F.clockP_min, i] = min(F.clock_P);
    F.clockP_min_t = F.tc(i);
    [F.clockP_max, i] = max(F.clock_P);
    F.clockP_max_t = F.tc(i);

    % W(k) over the memories 1/k, relative to the square of the mean rate (a time, in years)
    M = logspace(log10(5), log10(20 * 365.25), 90);
    F.mem_d = M;
    rate = Rb ./ d;
    rm = sum(Rb) / sum(d);
    avg = repmat(mean(reshape(rate, 12, []), 2), ny, 1);
    F.rbar_mm_d = rm;
    F.avgyear = avg(1:12);
    F.W_R = rc_filter(rate / rm, d, 1 ./ M) / 365.25;
    F.W_season = rc_filter(avg / rm, d, 1 ./ M) / 365.25;
    pr = v(rain) ./ d;
    pm = sum(v(rain)) / sum(d);
    F.W_P = rc_filter(pr / pm, d, 1 ./ M) / 365.25;
    save(fullfile(P.res, 'fk_rain.mat'), '-struct', 'F', '-v7');
    J = rmfield(F, {'rain', 'pet', 'nd', 'R', 'month_days', 'tc', 'clock_R', 'clock_P'});
    rc_write_json('fk_rain.json', J);
end

function s = yearstats(x)
% statistics of the annual totals X; thetaB holds the variance time from blocks of 1 to 5 years

    n = numel(x);
    m = mean(x);
    z = x - m;
    s.cv = std(x) / m;
    s.theta1 = s.cv^2;   % variance of the year / mean^2, in years

    s.r = [sum(z(2:end) .* z(1:end - 1)), sum(z(3:end) .* z(1:end - 2)), ...
        sum(z(4:end) .* z(1:end - 3))] / sum(z.^2);
    s.skew = mean(z.^3) / mean(z.^2)^1.5;
    for B = 1:5
        k = floor(n / B);
        y = sum(reshape(x(1:k * B), B, []), 1);
        s.thetaB(B) = var(y) / (B * m^2);
    end
end

function c = cv(x)
% coefficient of variation

    c = std(x) / mean(x);
end

function R = store(p, e, cap)
% overflow of the soil store: w <- w + p - e, clipped to [0, cap], full at the start

    w = cap;
    R = zeros(size(p));
    for j = 1:numel(p)
        w = w + p(j) - e(j);
        R(j) = max(w - cap, 0);
        w = min(max(w, 0), cap);
    end
end

function E = thornthwaite(t, nd, lat)
% potential evapotranspiration of every month (mm), Thornthwaite (1948), with the day length of
% the 15th

    J = [15 45 74 105 135 162 198 228 258 288 318 344];
    dec = 0.409 * sin(2 * pi * J / 365 - 1.39);
    N = 24 / pi * acos(-tand(lat) * tan(dec));
    I = sum((max(mean(t, 1), 0) / 5).^1.514);
    a = 6.75e-7 * I^3 - 7.71e-5 * I^2 + 1.792e-2 * I + 0.49239;
    E = 16 * (10 * max(t, 0) / I).^a .* (N / 12) .* (nd / 30);
end

function [yr, p, t] = readpower(f)
% years, monthly precipitation (mm/d) and temperature (degrees C) of the POWER file

    s = readlines(f);
    a = split(s(startsWith(s, 'PRECTOTCORR,')), ',');
    b = split(s(startsWith(s, 'T2M,')), ',');
    yr = str2double(a(:, 2));
    p = str2double(a(:, 3:14));
    t = str2double(b(:, 3:14));
end
