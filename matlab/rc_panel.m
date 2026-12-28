function rc_panel(a, letter, name)
%RC_PANEL  Letter and name of a panel.
%   RC_PANEL(A, LETTER, NAME) writes the letter (bold) and the name above the upper left
%   corner of the axes A and puts true minus signs in front of negative ticks.

    a.Units = 'centimeters';
    p = tightPosition(a);
    q = a.InnerPosition;
    x = p(1) - q(1);
    y = p(2) + p(4) - q(2);
    text(a, x, y + 0.13, ['\bf(' letter ')\rm  ' name], 'Units', 'centimeters', ...
        'FontSize', 10.45, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    rc_minus(a);
end
