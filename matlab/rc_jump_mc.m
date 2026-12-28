function [m, sq] = rc_jump_mc(L0, g0, LR, gR, C0, Rfun, rbar, nt, nr, keep)
%RC_JUMP_MC  Monte Carlo solution for events that pass at once.
%   [M, SQ] = RC_JUMP_MC(L0, G0, LR, GR, C0, RFUN, RBAR, NT, NR, KEEP) moves the solute by
%       dC/ds = LR*C + gR   over s = R/rbar days of mean recharge
%   for the recharge of a day, and lets the steady part of the flow, dC/dt = L0*C + g0,
%   act for the day. RFUN(k) returns the 1 x NR recharge rates (m/d) of day k. M and SQ
%   are the ensemble mean and mean square at the days KEEP.

    hR = 1.2 / full(max(abs(diag(LR))));
    m0 = max(1, ceil(full(max(abs(diag(L0)))) / 1.2));
    C = repmat(C0, 1, nr);
    m = zeros(numel(C0), numel(keep));
    sq = m;

    for k = 1:nt
        R = Rfun(k);
        j = find(R > 0);

        if ~isempty(j)
            s = R(j) / rbar;
            ns = ceil(max(s) / hR);
            X = C(:, j);
            for q = 1:ns, X = rk4(LR, gR, X, s / ns); end
            C(:, j) = X;
        end

        for q = 1:m0, C = rk4(L0, g0, C, 1 / m0); end

        i = find(k == keep);
        if ~isempty(i)
            m(:, i) = mean(C, 2);
            sq(:, i) = mean(C.^2, 2);
        end
    end
end

function C = rk4(L, g, C, h)
% one Runge-Kutta step, the length H may differ from column to column

    k1 = L * C + g;
    k2 = L * (C + 0.5 * h .* k1) + g;
    k3 = L * (C + 0.5 * h .* k2) + g;
    k4 = L * (C + h .* k3) + g;
    C = C + h / 6 .* (k1 + 2 * k2 + 2 * k3 + k4);
end
