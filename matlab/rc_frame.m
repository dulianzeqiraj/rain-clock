function rc_frame(a, xl, yl)
%RC_FRAME  Frame of a map or section.
%   RC_FRAME(A, XL, YL) sets the limits XL and YL and puts ticks outside, on the left and
%   below only.

    c = rc_colors();
    set(a, 'YDir', 'normal', 'Layer', 'top', 'TickDir', 'out', 'Box', 'off');
    xlim(a, xl);
    ylim(a, yl);

    plot(a, xl([1 2 2 1 1]), yl([1 1 2 2 1]), '-', 'Color', c.ink, 'LineWidth', 0.8, ...
        'Clipping', 'off');
end
