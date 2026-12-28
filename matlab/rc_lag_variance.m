function [v, v0] = rc_lag_variance(G, sto, rbar, theta, T, w)
%RC_LAG_VARIANCE  Variance of the rain clock in an aquifer with storage.
%   [V, V0] = RC_LAG_VARIANCE(G, STO, RBAR, THETA, T, W) returns the variance (d^2) at
%   every cell after the times T (d), from one run in which the mean recharge is switched
%   on over an aquifer at rest:
%       theta * int_0^T (q_on(u)/q - sto*h_on(u)/w)^2 du.
%   The first term is the flow through the faces of the cell, projected on the steady
%   flow. The second is the water in the column. W (m, n x 1) is its depth in the mean
%   state; it grows with the recharge and takes back a part of the gain in velocity. V0 is
%   the same without the second term. The random recharge starts from the steady state.

    dt = 5;
    n = G.n;
    Sd = sto .* G.area / dt;
    F = decomposition(spdiags(Sd, 0, n, n) + G.A, 'chol', 'lower');

    Qb = G.Tf .* (G.D' * (G.A \ (rbar * G.src)));
    U = G.toI + G.toJ;
    den = U * Qb.^2;
    kT = round(T(:)' / dt);

    h = zeros(n, 1);
    a = h;
    a0 = h;
    v = zeros(n, numel(kT));
    v0 = v;

    for k = 1:max(kT)
        h = F \ (Sd .* h + rbar * G.src);
        p = (U * (Qb .* (G.Tf .* (G.D' * h)))) ./ den;
        a = a + (p - sto .* h ./ w).^2 * dt;
        a0 = a0 + p.^2 * dt;

        j = find(k == kT);
        if ~isempty(j)
            v(:, j) = repmat(theta * a, 1, numel(j));
            v0(:, j) = repmat(theta * a0, 1, numel(j));
        end
    end
end
