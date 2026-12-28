function c = rc_colors()
%RC_COLORS  Colours of the series and of the maps.
%   C = RC_COLORS() returns the colours used in all figures.

    h = @(s) sscanf(s(2:end), '%2x')' / 255;

    c.blue = h('#1f5fbf');
    c.orange = h('#e4572e');
    c.aqua = h('#0e9f8e');
    c.violet = h('#7048c9');

    c.ink = [0.13 0.14 0.16];
    c.grey = [0.42 0.44 0.47];
    c.light = [0.70 0.72 0.75];
    c.band = [0.85 0.87 0.90];
    c.grid = [0.915 0.925 0.935];

    c.sea = [0.79 0.89 0.965];
    c.land = [0.955 0.945 0.915];
    c.water = [0.09 0.40 0.72];
end
