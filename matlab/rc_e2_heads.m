function R = rc_e2_heads()
%RC_E2_HEADS  Heads of the test aquifer under deterministic inputs.
%   R = RC_E2_HEADS() makes two comparisons. The first takes the mean and the standard
%   deviation of the heads of RC_E1_MC at four cells, over the realizations and over time
%   once the statistics are steady, against the run in which the mean recharge is switched
%   on over an aquifer at rest. The second takes, at all cells, the standard deviation
%   under a periodic series against that of the switch-on run. The series has the right W
%   at the slowest rate k1: a cosine of the angular frequency k1 where it stays positive,
%   regular pulses otherwise. Where one cosine works, five cosines fitted to W over the
%   forty slowest rates are tried as well.
%
%   The snapshot of all cells at one time is not used. With a short memory the heads are
%   shot noise, and the standard deviation of 600 values is known only to some 20%. Writes
%   results/e2_heads.mat and .json.

    P = rc_paths();
    S = rc_synthetic();
    G = S.G;
    n = S.n;
    th = S.theta;
    rb = S.rbar;

    lam = sort(eigs(G.A / S.d^2, 40, 'smallestabs'));
    sto = [1e-3 0.1];
    I = speye(n) * S.d^2;
    q = @(x) interp1(((1:numel(x))' - 0.5) / numel(x), sort(x(:)), [0.05 0.5 0.95]);
    R.sto = sto;
    R.theta_d = th;
    R.lam_ratio = lam(1:5)' / lam(1);

    for a = 1:2
        M = load(fullfile(P.res, sprintf('e1_mc_S%g.mat', sto(a))));
        k = lam / sto(a);
        k1 = k(1);
        R.memory_d(a) = 1 / k1;
        R.nr(a) = M.nr;

        % statistics of the Monte Carlo at the observation cells, after four memories and at
        % least two months
        o = M.obs;
        w = M.tobs > max(60, 3.8 / k1);
        X = double(M.hobs(:, w, :));
        m = mean(X, [2 3]);
        X = X - m;

        v = squeeze(mean(X.^2, 2));
        sd = sqrt(mean(v, 2));
        R.obs_x = S.X(o)';
        R.obs_mean_ratio(a, :) = (m ./ S.hbar(o))';
        R.obs_cv(a, :) = (sd ./ m)';

        R.obs_se(a, :) = (0.5 * std(v, 0, 2) / sqrt(M.nr) ./ mean(v, 2))';
        R.obs_from_d(a) = min(M.tobs(w));

        % switched-on mean recharge, the same daily steps as the Monte Carlo
        U = rc_switch_on(G, sto(a), rb, 1, ceil(12 / k1), 1, 1);
        s1 = sqrt(th * U.varh);
        R.on_ratio(a, :) = (s1(o) ./ sd)';
        R.on_mean_err(a) = max(abs(U.h - S.hbar)) / max(S.hbar);
        R.cv_all(a, :) = q(s1 ./ S.hbar);

        % one periodic series
        if 2 * th * k1 <= 1
            R.kind{a} = 'cosine';
            am = sqrt(2 * th * k1);
            R.amp(a) = am;
            R.period_d(a) = 2 * pi / k1;

            H = (1i * k1 * sto(a) * I + G.A) \ (am * rb * G.src);
            s2 = abs(H) / sqrt(2);
        else
            R.kind{a} = 'pulses';
            D = round(rc_pulse_spacing(k1, th));
            R.amp(a) = NaN;
            R.period_d(a) = D;

            F = decomposition(sto(a) * I + G.A, 'chol', 'lower');
            h = S.hbar;
            m = zeros(n, 1);
            m2 = m;
            np = 2 + ceil(8 / (k1 * D));

            for c = 1:np
                for j = 1:D
                    h = F \ (sto(a) * S.d^2 * h + G.src * (rb * D * (j == 1)));

                    if c == np
                        m = m + h / D;
                        m2 = m2 + h.^2 / D;
                    end
                end
            end

            s2 = sqrt(m2 - m.^2);
        end

        R.per(a, :) = q(s2 ./ s1);
        R.per_rms(a) = sqrt(mean((s2 ./ s1 - 1).^2));

        % five cosines, squared amplitudes from nonnegative least squares on W(k) = theta over
        % the 40 slowest rates
        w5 = k1 * 4.^(0:4);
        A = k ./ (k.^2 + w5.^2);
        a2 = lsqnonneg(A / th, ones(numel(k), 1));
        v = zeros(n, 1);

        for j = 1:numel(w5)
            if a2(j) > 0
                H = (1i * w5(j) * sto(a) * I + G.A) \ (sqrt(a2(j)) * rb * G.src);
                v = v + abs(H).^2 / 2;
            end
        end

        s3 = sqrt(v);
        R.five(a, :) = q(s3 ./ s1);
        R.five_rms(a) = sqrt(mean((s3 ./ s1 - 1).^2));
        R.five_amp(a, :) = sqrt(a2');

        R.map_on(:, a) = s1;
        R.map_per(:, a) = s2;
        R.map_five(:, a) = s3;
        fprintf(['S %g memory %.1f d, Monte Carlo: mean %s, SD of the switch-on run / ' ...
            'Monte Carlo %s (s.e. %s)\n   %s period %.0f d amp %.2f: SD / ' ...
            'switch-on 5/50/95 %s rms %.3f; five cosines %s rms %.3f\n'], sto(a), ...
            R.memory_d(a), mat2str(R.obs_mean_ratio(a, :), 4), ...
            mat2str(R.on_ratio(a, :), 4), mat2str(R.obs_se(a, :), 2), R.kind{a}, ...
            R.period_d(a), R.amp(a), mat2str(R.per(a, :), 3), R.per_rms(a), ...
            mat2str(R.five(a, :), 3), R.five_rms(a));
    end

    R.hbar = S.hbar;
    save(fullfile(P.res, 'e2_heads.mat'), '-struct', 'R', '-v7');
    J = rmfield(R, {'map_on', 'map_per', 'map_five', 'hbar'});
    rc_write_json('e2_heads.json', J);
end
