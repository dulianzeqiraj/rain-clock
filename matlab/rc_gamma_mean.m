function [c, sd] = rc_gamma_mean(s, Cs, t, vt)
%RC_GAMMA_MEAN  Mean concentration under a Gamma clock.
%   [C, SD] = RC_GAMMA_MEAN(S, CS, T, VT) returns the mean and the standard deviation of
%   C(tau) for a Gamma clock tau of mean T and variance VT. CS is the steady run stored at
%   the rain times S (uniform grid). Every interval is weighted with its exact Gamma
%   probability.

    a = t^2 / vt;
    b = vt / t;
    ds = s(2) - s(1);
    e = [0, s(1:end - 1) + ds / 2, Inf];   % the level s(k) stands for the interval around it
    p = diff(gammainc(min(e, 1e300) / b, a));
    if gammainc(s(end) / b, a, 'upper') > 1e-6
        error('rc:gamma', 'the steady run is too short for this clock');
    end
    c = Cs * p';
    sd = sqrt(max((Cs.^2) * p' - c.^2, 0));
end
