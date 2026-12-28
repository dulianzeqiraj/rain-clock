function R = rc_e4_unconfined()
%RC_E4_UNCONFINED  Travel times in an unconfined strip.
%   R = RC_E4_UNCONFINED() solves the full Boussinesq equation
%       n dh/dt = d/dx(K h dh/dx) + R(t)
%   under random recharge events, with no flow at the divide x = 0 and h = h0 at the river
%   x = L. A water particle moves with the velocity -K dh/dx / n from x0. Its arrival time
%   at x1 is compared with the law of the rain clock. Writes results/e4_unconfined.mat and
%   .json.

    P = rc_paths();
    yr = 365.25;
    L = 2000;               % length of the strip, m
    n = 0.2;                % specific yield, also used as porosity
    h0 = 10;                % head of the river above the base, m
    rb = 1e-3;              % mean recharge, m/d
    lam = 4 / yr;           % recharge events per day
    th = 2 / lam;           % variance time, d
    x0 = 300;               % start of the particle, m from the divide
    x1 = 1500;              % end of its path, m from the divide
    m = 160;                % number of cells
    nr = 2000;              % number of realizations
    dt = 2;                 % time step, d
    Kv = [10 30 100 300];   % hydraulic conductivity, m/d
    dx = L / m;
    x = ((1:m)' - 0.5) * dx;

    R.K = Kv;
    R.L = L;
    R.n = n;
    R.h0 = h0;
    R.rbar = rb;
    R.theta_yr = th / yr;
    R.x0 = x0;
    R.x1 = x1;
    R.nr = nr;

    for a = 1:numel(Kv)
        K = Kv(a);
        rng(P.seed + 40 + a, 'twister');
        f = rc_storms(lam, rb, dt, nr);
        hs = sqrt(h0^2 + rb / K * (L^2 - x.^2));   % steady state for the mean recharge
        Tb = travel(@(z) sqrt(h0^2 + rb / K * (L^2 - z.^2)), n, rb, x0, x1);

        h = repmat(hs, 1, nr);
        Z = x0 * ones(1, nr);
        T = nan(1, nr);
        t = 0;
        col = 1:nr;
        sh = 0;
        sh2 = 0;
        ns = 0;

        while any(isnan(T)) && t < 12 * Tb
            h = step(h, f(1), K, n, h0, dx, dt);
            t = t + dt;

            % velocity at the particle, v = K/n*g with g = -dh/dx on the faces x = 0 to L,
            % linear between them
            g = [zeros(1, nr); -diff(h) / dx; (h(m, :) - h0) / (dx / 2)];
            s = Z / dx;
            i = min(floor(s), m - 1);
            w = s - i;
            v = K / n * (g(i + 1 + (col - 1) * (m + 1)) .* (1 - w) + ...
                g(i + 2 + (col - 1) * (m + 1)) .* w);
            Zn = Z + v * dt;
            hit = isnan(T) & Zn >= x1;
            T(hit) = t - dt + dt * (x1 - Z(hit)) ./ (Zn(hit) - Z(hit));
            Z = min(Zn, L);

            if t > 5 * yr
                sh = sh + mean(h(1, :));
                sh2 = sh2 + mean(h(1, :).^2);
                ns = ns + 1;
            end
        end

        R.T_steady(a) = Tb / yr;
        R.T_mean(a) = mean(T) / yr;
        R.T_sd(a) = std(T) / yr;
        R.done(a) = mean(~isnan(T));

        R.sd_law(a) = sqrt(th * Tb + th^2 / 4) / yr;
        R.mean_law(a) = (Tb + th / 2) / yr;
        Tm = K * mean(hs);
        R.memory_yr(a) = 4 * n * L^2 / (pi^2 * Tm) / yr;

        % delay of the clock by the storage, first mode: variance theta*(T - 3/(2k)) for a start
        % from the steady state
        k = 1 / (R.memory_yr(a) * yr);
        vt = th * (Tb - 2 * (1 - exp(-k * Tb)) / k + (1 - exp(-2 * k * Tb)) / (2 * k));
        R.sd_lag(a) = sqrt(vt) / yr;
        R.cv_head(a) = sqrt(sh2 / ns - (sh / ns)^2) / (sh / ns);
        q = sort(T) / yr;
        p = [0.05 0.25 0.5 0.75 0.95];
        R.q_mc(a, :) = interp1(((1:nr) - 0.5) / nr, q, p);
        R.q_law(a, :) = arrayfun(@(u) quant_law(u, Tb, lam), p) / yr;

        % first-order decay on the way from x0 to x1: the mean of exp(-mu T) against the reduced
        % decay rate mu/(1+mu/lam)
        mu = [1 2 4] / Tb;
        R.decay_muT = [1 2 4];
        R.decay_mc(a, :) = mean(exp(-mu' .* T), 2)';
        R.decay_steady(a, :) = exp(-mu * Tb);

        R.decay_law(a, :) = exp(-mu * Tb ./ (1 + mu / lam)) ./ (1 + mu / lam);
        fprintf(['K %g: memory %.2f yr, CV of head at divide %.2f, T steady %.2f, MC ' ...
            '%.2f +- %.2f, law %.2f +- %.2f, lag %.2f; done %.3f\n'], K, R.memory_yr(a), ...
            R.cv_head(a), R.T_steady(a), R.T_mean(a), R.T_sd(a), R.mean_law(a), ...
            R.sd_law(a), R.sd_lag(a), R.done(a));
        fprintf('   q MC %s\n   q law %s\n', mat2str(R.q_mc(a, :), 4), ...
            mat2str(R.q_law(a, :), 4));
        fprintf('   decay MC %s law %s steady %s\n', mat2str(R.decay_mc(a, :), 4), ...
            mat2str(R.decay_law(a, :), 4), mat2str(R.decay_steady(a, :), 4));
    end

    save(fullfile(P.res, 'e4_unconfined.mat'), '-struct', 'R', '-v7');
    rc_write_json('e4_unconfined.json', R);
end

function h = step(h, r, K, n, h0, dx, dt)
% one implicit step, the conductance K*h taken from the arithmetic mean of the old heads; Thomas
% algorithm for all columns

    [m, nr] = size(h);
    T = K * 0.5 * (h(1:m - 1, :) + h(2:m, :)) / dx^2;
    Tb = K * 0.5 * (h(m, :) + h0) / (dx^2 / 2);
    lo = [zeros(1, nr); T];
    up = [T; zeros(1, nr)];
    d = n / dt + lo + up;
    d(m, :) = d(m, :) + Tb;
    b = n / dt * h + r;
    b(m, :) = b(m, :) + Tb * h0;
    for i = 2:m
        w = lo(i, :) ./ d(i - 1, :);
        d(i, :) = d(i, :) - w .* up(i - 1, :);
        b(i, :) = b(i, :) + w .* b(i - 1, :);
    end
    h(m, :) = b(m, :) ./ d(m, :);
    for i = m - 1:-1:1
        h(i, :) = (b(i, :) + up(i, :) .* h(i + 1, :)) ./ d(i, :);
    end
end

function T = travel(hf, n, rb, a, b)
% steady travel time int n h(z) / (rb z) dz

    T = integral(@(z) n * hf(z) ./ (rb * z), a, b, 'RelTol', 1e-10);
end

function t = quant_law(p, Tb, lam)
% quantile of the arrival time for exponential events: sum of N+1 exponential waiting times, N
% Poisson(lam*Tb)

    F = @(t) law_cdf(t, Tb, lam) - p;
    t = fzero(F, [1e-6, 20 * (Tb + 1 / lam)]);
end

function F = law_cdf(t, Tb, lam)
% distribution function of that sum

    a = lam * Tb;
    m = 0:ceil(a + 12 * sqrt(a) + 40);
    w = exp(m * log(a) - a - gammaln(m + 1));
    F = sum(w .* gammainc(lam * t, m + 1));
end
