function W = rc_filter(x, dt, k)
%RC_FILTER  The function W(k) of a recharge record.
%   W = RC_FILTER(X, DT, K) reads the record X (rates in steps of the lengths DT, d) with
%   a linear reservoir of the rate K. The record, less its mean, is repeated without end
%   and drives y' = -k*y + x. The variance of y over time is W(k)/(2k). The integration
%   inside a step is exact. W has the unit of X^2 times d.

    x = x(:);
    dt = dt(:);
    x = x - sum(x .* dt) / sum(dt);
    T = sum(dt);
    W = zeros(size(k));

    for q = 1:numel(k)
        a = k(q);
        e = exp(-a * dt);
        f = x / a;
        y = 0;
        for j = 1:numel(x), y = y * e(j) + f(j) * (1 - e(j)); end
        y = y / (1 - exp(-a * T));   % periodic state at the start of the record
        m2 = 0;
        m1 = 0;

        for j = 1:numel(x)
            c = y - f(j);   % y(t) = f + c exp(-a t)
            m1 = m1 + f(j) * dt(j) + c * (1 - e(j)) / a;
            m2 = m2 + f(j)^2 * dt(j) + 2 * f(j) * c * (1 - e(j)) / a + ...
                c^2 * (1 - e(j)^2) / (2 * a);
            y = f(j) + c * e(j);
        end

        W(q) = 2 * a * (m2 / T - (m1 / T)^2);
    end
end
