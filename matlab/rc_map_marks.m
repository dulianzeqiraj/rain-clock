function rc_map_marks(a, box, north, scale)
%RC_MAP_MARKS  North arrow and scale bar of a map.
%   RC_MAP_MARKS(A, BOX, NORTH, SCALE) puts the foot of the arrow at NORTH and the left
%   end of a bar of 5 km at SCALE (km), in the frame BOX.

    h = (box(4) - box(3)) / 30;
    x = north(1);
    y = north(2);
    patch(a, x + [0 -0.42 0] * h, y + [0.35 0 1.7] * h, 'k', 'EdgeColor', 'k', ...
        'LineWidth', 0.5);
    patch(a, x + [0 0.42 0] * h, y + [0.35 0 1.7] * h, 'w', 'EdgeColor', 'k', 'LineWidth', 0.5);

    text(a, x, y + 1.8 * h, 'N', 'FontWeight', 'bold', 'FontSize', 9.35, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    x = scale(1);
    y = scale(2);
    w = 0.28 * h;

    patch(a, x + [0 2.5 2.5 0], y + [0 0 w w], 'k', 'EdgeColor', 'k', 'LineWidth', 0.5);
    patch(a, x + [2.5 5 5 2.5], y + [0 0 w w], 'w', 'EdgeColor', 'k', 'LineWidth', 0.5);

    text(a, x, y + 1.4 * w, '0', 'FontSize', 8.25, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom');
    text(a, x + 5.35, y + 1.4 * w, '5 km', 'FontSize', 8.25, 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom');
end
