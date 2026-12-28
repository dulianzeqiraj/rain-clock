function g = rc_legend(a, h, s, varargin)
%RC_LEGEND  Legend with short keys and no frame.
%   G = RC_LEGEND(A, H, S, ...) adds a legend to the axes A for the handles H with the
%   labels S. The other arguments go to LEGEND.

    g = legend(a, h, s, 'AutoUpdate', 'off', 'Color', 'w', 'EdgeColor', 'none', varargin{:});

    if isprop(g, 'IconColumnWidth')
        g.IconColumnWidth = 18;
    else
        g.ItemTokenSize = [18 12];
    end
end
