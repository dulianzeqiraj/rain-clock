function R = rc_fk_heads()
%RC_FK_HEADS  Heads of Fushe-Kuqe under deterministic recharge series.
%   R = RC_FK_HEADS() compares the heads under the record of 1981-2025 with those under a
%   series of the same W, the average year times slow cycles,
%       m(t)*(1 + sum b_j*cos(2*pi*t/n_j)).
%   The periods follow from the memory of the aquifer: n_1 is about 2*pi times the memory,
%   every further one is a quarter of the one before, and none is shorter than 3 years.
%   The products of the average year with cosines of different periods share no frequency,
%   so W of the series is linear in the squares of the amplitudes. These follow from
%   W_series = W_record at the rates k1, 4*k1 and 16*k1. The record is repeated, and the
%   statistics are those of the periodic state. The first cosine alone and the average
%   year alone are run as well. Writes results/fk_heads.mat and .json.

    P = rc_paths();
    yr = 365.25;
    M = rc_fk_flow();
    G = M.G;
    F = load(fullfile(P.res, 'fk_rain.mat'));
    [names, wc] = rc_fk_wells(M);

    d = F.month_days;
    rec = F.R(:, F.base) ./ d;
    rec = rec / (sum(rec .* d) / sum(d));   % relative rate
    avg = reshape(F.avgyear, [], 1);
    d12 = repmat(yr / 12, 12, 1);
    avg = avg / mean(avg);
    st = [1e-3 1e-2 0.05 0.1 0.2];
    B = M.B;
    R = struct('sto', st, 'names', {names}, 'dist', M.dist(wc));

    for a = 1:numel(st)
        sa = st(a) ./ B .* G.area;
        k1 = eigs(spdiags(1 ./ sa, 0, M.n, M.n) * G.A, 1, 'smallestabs');
        mem = 1 / k1 / yr;
        R.memory_yr(a) = mem;

        n0 = max(3, 2 * pi * mem);
        J = 1 + max(0, floor(log(n0 / 3) / log(4) + 0.08));
        n = max(3, round(n0 / 4^(J - 1))) * 4.^(J - 1:-1:0);
        N = n(1);

        t = ((1:12 * N)' - 0.5) / 12;
        dn = repmat(d12, N, 1);
        base = repmat(avg, N, 1);
        k = k1 * 4.^(0:J - 1);
        W0 = zeros(J, 1);
        Wa = W0;
        A = zeros(J);

        for i = 1:J
            W0(i) = rc_filter(rec, d, k(i));
            Wa(i) = rc_filter(avg, d12, k(i));
            for j = 1:J
                A(i, j) = rc_filter(base .* (1 + cos(2 * pi * t / n(j))), dn, k(i)) - Wa(i);
            end
        end

        x = lsqnonneg(A ./ W0, (W0 - Wa) ./ W0);
        b = sqrt(x)';
        b1 = sqrt((W0(1) - Wa(1)) / A(1, 1));
        s = base .* (1 + sum(b .* cos(2 * pi * t ./ n), 2));
        s1 = base .* (1 + b1 * cos(2 * pi * t / N));

        R.J(a) = J;
        R.periods{a} = n;
        R.amps{a} = b;
        R.b1(a) = b1;
        R.min_factor(a) = min(1 + sum(b .* cos(2 * pi * (0:0.001:1)' * N ./ n), 2));
        R.mean_series(a) = mean(s);

        R.W_check(a) = max(abs(arrayfun(@(q) rc_filter(s, dn, q), k)' ./ W0 - 1));
        R.W_record_yr(a) = W0(1) / yr;
        R.W_avgyear_yr(a) = Wa(1) / yr;
        [m0, q0] = periodicflow(G, sa, M.rbar * rec, d, M.phi, wc);
        [m1, q1] = periodicflow(G, sa, M.rbar * s, dn, M.phi, wc);
        [~, q2] = periodicflow(G, sa, M.rbar * s1, dn, M.phi, wc);
        [~, q3] = periodicflow(G, sa, M.rbar * avg, d12, M.phi, wc);

        R.cv_record(a, :) = (q0 ./ m0)';
        R.ratio_series(a, :) = (q1 ./ q0)';
        R.ratio_one(a, :) = (q2 ./ q0)';
        R.ratio_avgyear(a, :) = (q3 ./ q0)';
        R.mean_ratio(a, :) = (m1 ./ m0)';

        R.sdh_record(a, :) = (q0 ./ B(wc))';
        fprintf(['S %g memory %.2f yr periods %s amplitudes %s, smallest factor %.2f, ' ...
            'W error %.1e: SD series/record %.2f to %.2f, first cosine %.2f to ' ...
            '%.2f, average year only %.2f to %.2f, CV record %.3f to %.3f\n'], st(a), mem, ...
            mat2str(n), mat2str(b, 3), R.min_factor(a), R.W_check(a), ...
            min(R.ratio_series(a, :)), max(R.ratio_series(a, :)), min(R.ratio_one(a, :)), ...
            max(R.ratio_one(a, :)), min(R.ratio_avgyear(a, :)), max(R.ratio_avgyear(a, :)), ...
            min(R.cv_record(a, :)), max(R.cv_record(a, :)));
    end

    save(fullfile(P.res, 'fk_heads.mat'), '-struct', 'R', '-v7');
    rc_write_json('fk_heads.json', R);
end

function [m, s] = periodicflow(G, sa, r, d, phi, wc)
% periodic state of the flow under the monthly rates r (month lengths d), four implicit steps
% per month

    n = G.n;
    u = unique(d);
    F = cell(numel(u), 1);
    for q = 1:numel(u)
        F{q} = decomposition(spdiags(sa * 4 / u(q), 0, n, n) + G.A, 'chol', 'lower');
    end

    [~, iu] = ismember(d, u);
    h = phi;
    T = sum(d);
    k1 = eigs(spdiags(1 ./ sa, 0, n, n) * G.A, 1, 'smallestabs');
    np = 1 + ceil(6 / (k1 * T));

    for c = 1:np
        m = zeros(numel(wc), 1);
        s = m;

        for j = 1:numel(r)
            c4 = sa * 4 / d(j);

            for q = 1:4
                h = F{iu(j)} \ (c4 .* h + G.src * r(j));
                m = m + h(wc) * d(j) / 4;
                s = s + h(wc).^2 * d(j) / 4;
            end
        end
    end

    m = m / T;
    s = sqrt(s / T - m.^2);
end
