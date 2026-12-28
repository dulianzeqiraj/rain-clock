function R = rc_e4_backward()
%RC_E4_BACKWARD  Spread of the arrival time from one run backward in time.
%   R = RC_E4_BACKWARD() treats the unconfined strip of RC_E4_UNCONFINED. The flow
%   equation is linearized about the steady state hs,
%       n dh'/dt = K d2(hs h')/dx2 + R'.
%   The particle moves on its steady path X(t). Its velocity changes by the fraction
%   w(t)'*h' = q'/q - h'/hs at X(t). The solution psi of
%       -n dpsi/dt = -A'*psi + w,   psi(Tbar) = 0
%   gives f(u) = rbar*sum(psi), the time gained per unit of time of mean recharge that
%   falls at u, and Var T = theta * int f^2 du. The mean arrival and the mean of
%   exp(-mu*T) are computed with the water of an event added to the steady volume. Reads
%   results/e4_unconfined.mat; writes results/e4_backward.mat and .json.

    P = rc_paths();
    E = load(fullfile(P.res, 'e4_unconfined.mat'));
    yr = 365.25;

    L = E.L;
    n = E.n;
    h0 = E.h0;
    rb = E.rbar;
    th = E.theta_yr * yr;
    lam = 2 / th;
    m = 160;
    dx = L / m;
    x = ((1:m)' - 0.5) * dx;

    R.K = E.K;
    R.event_m = 0.5 * th * rb;
    R.event_delay_yr = 0.5 * th * log(E.x1 / E.x0) / yr;
    R.se_sd = 1 / sqrt(2 * E.nr);
    z = exp(linspace(log(E.x0), log(E.x1), 20001));

    for a = 1:numel(E.K)
        K = E.K(a);
        hs = @(s) sqrt(h0^2 + rb / K * (L^2 - s.^2));
        h = hs(x);
        t = cumtrapz(z, n * hs(z) ./ (rb * z));
        Tb = t(end);

        c = K / dx^2;
        dg = 2 * c * h;
        dg(1) = c * h(1);
        dg(m) = 3 * c * h(m);
        A = spdiags([-c * h, dg, -c * h], -1:1, m, m);

        N = round(Tb / 2);
        dt = Tb / N;
        F = decomposition(n / dt * speye(m) + A');
        psi = zeros(m, 1);
        f = zeros(N + 1, 1);

        for k = N:-1:1
            X = interp1(t, z, (k - 0.5) * dt);
            w = zeros(m, 1);
            i = floor(X / dx);
            g = X / dx - i;   % faces i and i+1 around the particle
            w(i:i + 2) = K / dx * [(1 - g) * h(i); (2 * g - 1) * h(i + 1); ...
                -g * h(i + 2)] / (rb * X);
            j = floor(X / dx + 0.5);
            g = X / dx + 0.5 - j;
            w(j:j + 1) = w(j:j + 1) - [1 - g; g] / hs(X);
            psi = F \ (n / dt * psi + w);
            f(k) = rb * sum(psi);
        end

        s = 1 - (hs(z).^2 - h0^2) ./ (2 * hs(z).^2);   % dln v / dln r of the steady flow

        R.T_steady(a) = Tb / yr;
        R.sd(a) = sqrt(th * trapz(f.^2) * dt) / yr;
        R.share_min(a) = min(s);
        R.share_max(a) = max(s);

        R.water_m(a, :) = n * hs([E.x0 E.x1]);
        R.divide_ratio(a) = hs(0) / h0;
        R.sd_long(a) = sqrt(th * trapz(t, s.^2)) / yr;
        R.ratio_sd(a) = R.sd(a) / E.T_sd(a);

        Tw = Tb + th / 2 * log(E.x1 / E.x0);
        mu = E.decay_muT / Tb;
        R.mean_rule(a) = (Tw + th / 2) / yr;
        R.ratio_mean(a) = R.mean_rule(a) / E.T_mean(a);

        R.decay_rule(a, :) = exp(-mu * Tw ./ (1 + mu / lam)) ./ (1 + mu / lam);
        R.ratio_decay(a, :) = R.decay_rule(a, :) ./ E.decay_mc(a, :);
        R.ratio_decay_mean(a, :) = E.decay_steady(a, :) ./ E.decay_mc(a, :);
        R.f{a} = f;
        R.t{a} = (0:N)' * dt / yr;
        fprintf(['K %g: SD of T: MC %.3f, backward run %.3f, without memory %.3f, law ' ...
            '%.3f; share %.2f to %.2f; mean MC %.2f rule %.2f; decay ratio %s\n'], K, ...
            E.T_sd(a), R.sd(a), R.sd_long(a), E.sd_law(a), min(s), max(s), E.T_mean(a), ...
            R.mean_rule(a), mat2str(R.ratio_decay(a, :), 3));
    end

    save(fullfile(P.res, 'e4_backward.mat'), '-struct', 'R', '-v7');
    J = rmfield(R, {'f', 't'});
    rc_write_json('e4_backward.json', J);
end
