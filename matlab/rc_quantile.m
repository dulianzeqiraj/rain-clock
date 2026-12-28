function q = rc_quantile(x, p)
%RC_QUANTILE  Quantiles of a sample.
%   Q = RC_QUANTILE(X, P) interpolates linearly between the sorted values of X, which have
%   the probabilities (i - 1/2)/n.

    x = sort(x(:));
    n = numel(x);
    q = interp1(((1:n)' - 0.5) / n, x, p);
end
