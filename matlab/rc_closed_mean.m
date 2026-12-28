function [C, t] = rc_closed_mean(L0, g0, LR, gR, lam, C0, T, dt)
%RC_CLOSED_MEAN  Expected concentration when a part of the flow is steady.
%   [C, T] = RC_CLOSED_MEAN(L0, G0, LR, GR, LAM, C0, T, DT) solves
%       dC/dt = L0*C + g0 + lam*(w - C),   (I - LR/lam)*w = C + gR/lam
%   for recharge events of exponential depth with the rate LAM. L0, G0 belong to the
%   steady part (seepage, wells, decay), LR, GR to the flow of the mean recharge. The time
%   steps are fourth-order Runge-Kutta steps of DT days. The columns of C are the fields
%   at the times T, which are multiples of DT.

    n = numel(C0);
    F = decomposition(speye(n) - LR / lam, 'lu');
    f = @(c) L0 * c + g0 + lam * (F \ (c + gR / lam) - c);

    k = round(T / dt);
    C = zeros(n, numel(T));
    c = C0;
    q = 1;

    for j = 1:k(end)
        k1 = f(c);
        k2 = f(c + dt / 2 * k1);
        k3 = f(c + dt / 2 * k2);
        k4 = f(c + dt * k3);
        c = c + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4);

        if j == k(q)
            C(:, q) = c;
            q = q + 1;
        end
    end

    t = k * dt;
end
