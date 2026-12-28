function q = rc_clock_quantiles(s, Cs, t, vt, p)
%RC_CLOCK_QUANTILES  Quantiles of the concentration under a Gamma clock.
%   Q = RC_CLOCK_QUANTILES(S, CS, T, VT, P) returns the quantiles P of C(tau) for a Gamma
%   clock of mean T and variance VT. CS (cells x rain times S) is the steady run. Every
%   rain time gets the exact Gamma probability of the interval around it, so the quantiles
%   also hold for curves that rise and fall. Q is cells x numel(P).

    a = t^2 / vt;
    b = vt / t;
    ds = s(2) - s(1);
    w = diff(gammainc(min([0, s(1:end - 1) + ds / 2, Inf], 1e300) / b, a));
    w = w / sum(w);
    n = size(Cs, 1);
    q = zeros(n, numel(p));
    for i = 1:n
        [c, j] = sort(Cs(i, :));
        F = cumsum(w(j));
        for k = 1:numel(p), q(i, k) = c(find(F >= p(k), 1)); end
    end
end
