function c = rc_poisson_mean(lev, x)
%RC_POISSON_MEAN  Expected concentration for exponential events.
%   C = RC_POISSON_MEAN(LEV, X) sums Poisson(m; x) times the m-th backward Euler level
%   over m. The columns of LEV are the levels 0 to M of steps of the length 1/lambda, and
%   X = lambda*t is the expected number of events.

    m = 0:size(lev, 2) - 1;
    p = exp(m * log(x) - x - gammaln(m + 1));

    if 1 - sum(p) > 1e-10
        error('rc:poisson', ...
            'more backward Euler levels are needed (missing weight %.1e)', 1 - sum(p));
    end

    c = lev * p';
end
