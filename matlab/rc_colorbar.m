function cb = rc_colorbar(a, p, lab)
%RC_COLORBAR  Narrow colour bar of a map or section.
%   CB = RC_COLORBAR(A, P, LAB) adds a colour bar to the axes A at the position P (cm in
%   the figure) with the label LAB above it.

    a.Units = 'centimeters';
    q = a.Position;
    cb = colorbar(a);
    cb.Units = 'centimeters';
    cb.Position = p;
    a.Position = q;

    cb.Box = 'on';
    cb.LineWidth = 0.5;
    cb.TickDirection = 'in';
    cb.FontSize = 9.35;
    cb.Label.String = lab;
    cb.Label.FontSize = 9.9;
end
