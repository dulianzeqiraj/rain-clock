function R = rc_e1_same_rain()
%RC_E1_SAME_RAIN  The rain clock without the sampling error of the rain.
%   R = RC_E1_SAME_RAIN() reads the steady run at the clocks of the 600 realizations of
%   RC_E1_MC. The rain is drawn again from the same random stream, so its sampling error
%   drops out and the error of the clock itself is left. For S = 0.001 every realization
%   has one clock, the accumulated recharge. For S = 0.1 every cell and realization has
%   its own, the accumulated velocity over the steady velocity to first order. This is the
%   flow through the faces of the cell over the steady flow, less the growth of the water
%   in the column, from a flow run with steps of 5 days. The distance of the average over
%   the 600 clocks from its expectation is stored too. Writes results/e1_same.mat and
%   .json.

    P = rc_paths();
    S = rc_synthetic();
    G = S.G;
    yr = 365.25;
    sto = [1e-3 0.1];
    th = S.theta;
    b = 5;
    A1 = S.d^2;
    ev = 0.5 * th * S.rbar * A1;

    err = @(c, ref) sum(abs(c - ref)) / sum(ref);
    R.sto = sto;
    R.event_m = ev / A1;

    for a = 1:2
        M = load(fullfile(P.res, sprintf('e1_mc_S%g.mat', sto(a))));
        nt = M.nt;
        nr = M.nr;
        keep = M.keep(:)';

        rng(P.seed + 1, 'twister');
        f = rc_storms(S.lam, S.rbar, 1, nr);
        D = zeros(ceil(nt / b), nr);
        cum = zeros(1, nr);
        tau = zeros(3, nr);

        for k = 1:nt
            r = f(k);
            cum = cum + r;
            D(ceil(k / b), :) = D(ceil(k / b), :) + r;
            i = find(k == keep);
            if ~isempty(i), tau(i, :) = cum / S.rbar; end
        end

        R.rain_check(a) = max(abs(cum - M.cum));
        R.clock_mean_ratio(a, :) = mean(tau, 2)' ./ keep;
        R.clock_var_ratio(a, :) = var(tau, 1, 2)' ./ (th * keep);
        V = S.V + sto(a) * A1 * S.hbar;
        [L, g] = rc_transport(G, S.Qbar, S.rbar, V + ev, S.al, S.d, 0);
        [~, Cs] = rc_steady_run(L, g, S.C0, 34 * yr, 5);
        [Lm, gm] = rc_transport(G, S.Qbar, S.rbar, V, S.al, S.d, 0);
        [~, Cm] = rc_steady_run(Lm, gm, S.C0, 34 * yr, 5);
        [~, lev] = rc_implicit(L, g, S.C0, 1 / S.lam, 140);

        if a == 2   % the clock of every cell
            F = decomposition(spdiags(sto(a) * G.area / b, 0, S.n, S.n) + G.A, 'chol', 'lower');
            h = repmat(S.hbar, 1, nr);
            c = zeros(S.n, nr);
            loc = cell(1, 3);

            U = G.toI + G.toJ;
            den = U * S.Qbar.^2;
            kb = round(keep / b);
            w = V / A1;

            for k = 1:kb(3)
                h = F \ (sto(a) * A1 / b * h + G.src * (D(k, :) / b));
                c = c + b * ((U * (S.Qbar .* (G.Tf .* (G.D' * h)))) ./ den - sto(a) * ...
                    (h - S.hbar) ./ w);
                i = find(k == kb);
                if ~isempty(i), loc{i} = c; end
            end
        end

        for q = 1:3
            mc = M.mean(:, q);
            x = readat(Cs, tau(q, :) / 5);
            R.sampling(a, q) = err(x, rc_poisson_mean(lev, S.lam * keep(q)));
            R.err_global(a, q) = err(x, mc);
            R.err_global_dry(a, q) = err(readat(Cm, tau(q, :) / 5), mc);

            if a == 2
                R.err_same(a, q) = err(readloc(Cs, loc{q} / 5), mc);
                R.err_same_dry(a, q) = err(readloc(Cm, loc{q} / 5), mc);
                R.local_var_ratio(q) = median(var(loc{q}, 1, 2)) / (th * keep(q));
            else
                R.err_same(a, q) = R.err_global(a, q);
                R.err_same_dry(a, q) = R.err_global_dry(a, q);
            end
        end
    end

    disp(R);
    save(fullfile(P.res, 'e1_same.mat'), '-struct', 'R', '-v7');
    rc_write_json('e1_same.json', R);
end

function c = readat(C, x)
% mean over the realizations of the columns of C at the positions x (0 is the first column),
% linear between columns

    i = min(floor(x), size(C, 2) - 2);
    w = x - i;
    c = (C(:, i + 1) * (1 - w)' + C(:, i + 2) * w') / numel(x);
end

function c = readloc(C, X)
% the same with a position for every cell and realization

    n = size(C, 1);
    X = max(X, 0);
    i = min(floor(X), size(C, 2) - 2);
    w = X - i;
    j = (1:n)';
    c = mean(C(j + i * n) .* (1 - w) + C(j + (i + 1) * n) .* w, 2);
end
