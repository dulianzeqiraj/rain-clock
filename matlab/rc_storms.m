function f = rc_storms(lam, rbar, dt, nr)
%RC_STORMS  Recharge of independent events.
%   F = RC_STORMS(LAM, RBAR, DT, NR) returns a function: F(k) gives the 1 x NR mean rates
%   (m/d) of a step of DT days. The events arrive as a Poisson process with LAM per day,
%   their depths are exponential, and the mean rate is RBAR (m/d).

    alpha = rbar / lam;
    f = @(k) rates(lam, alpha, dt, nr);
end

function R = rates(lam, alpha, dt, nr)
% mean rates of one step (m/d)

    n = counts(lam * dt, nr);
    R = zeros(1, nr);
    m = max(n);
    if m > 0
        E = -alpha * log(rand(m, nr));
        R = sum(E .* ((1:m)' <= n), 1) / dt;
    end
end

function n = counts(mu, nr)
% numbers of events, Poisson distributed with the mean MU, by inversion

    u = rand(1, nr);
    n = zeros(1, nr);
    p = exp(-mu);
    c = p;
    k = 0;

    while any(u > c)
        k = k + 1;
        n = n + (u > c);
        p = p * mu / k;
        c = c + p;

        if k > 1000, break; end
    end
end
