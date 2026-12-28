function m = rc_rainbow(n)
%RC_RAINBOW  Colour scale for the maps of properties.
%   M = RC_RAINBOW(N) returns N colours from blue over green and yellow to red. It is
%   TURBO without its dark ends.

    if nargin < 1, n = 256; end
    t = turbo(256);
    t = t(18:238, :);
    m = interp1(linspace(0, 1, size(t, 1)), t, linspace(0, 1, n));
end
