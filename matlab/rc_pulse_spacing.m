function D = rc_pulse_spacing(k, W)
%RC_PULSE_SPACING  Spacing of regular recharge pulses.
%   D = RC_PULSE_SPACING(K, W) returns the spacing D (d) of equal pulses whose function W
%   equals W at the rate K (1/d). W is a time, relative to the square of the mean rate:
%       D*coth(k*D/2) - 2/k = W.
%   The left side grows from 0 without bound, so D is unique.

    f = @(D) D .* coth(k * D / 2) - 2 / k - W;
    hi = W + 2 / k;
    while f(hi) < 0, hi = 2 * hi; end
    D = fzero(f, [1e-6 * hi, hi]);
end
