function m = rc_plume_map(n)
%RC_PLUME_MAP  Colour scale for concentrations.
%   M = RC_PLUME_MAP(N) returns N colours: white where there is no solute, then the order
%   of the rainbow.

    if nargin < 1, n = 256; end
    a = [1 1 1; 0.80 0.91 0.99; 0.45 0.74 0.97; 0.16 0.62 0.86; 0.16 0.76 0.62; ...
        0.52 0.85 0.35; 0.97 0.89 0.22; 0.99 0.62 0.13; 0.89 0.24 0.13; 0.60 0.04 0.12];
    m = interp1(linspace(0, 1, size(a, 1)), a, linspace(0, 1, n), 'pchip');
    m = min(max(m, 0), 1);
end
