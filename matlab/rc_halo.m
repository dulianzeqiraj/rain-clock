function rc_halo(a, x, y, s, r, varargin)
%RC_HALO  Label with a white rim.
%   RC_HALO(A, X, Y, S, R, ...) writes the text S at (X, Y) with a white rim of the radius
%   R (data units), readable on every colour of a map. The other arguments go to TEXT.

    for t = 0:30:330
        text(a, x + r * cosd(t), y + r * sind(t), s, varargin{:}, 'Color', 'w');
    end
    text(a, x, y, s, varargin{:});
end
