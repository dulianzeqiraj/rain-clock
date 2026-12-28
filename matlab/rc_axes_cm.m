function a = rc_axes_cm(f, p)
%RC_AXES_CM  Axes at a position given in centimetres.
%   A = RC_AXES_CM(F, P) adds axes to the figure F. P = [x y w h] is counted from the
%   lower left corner.

    a = axes(f, 'Units', 'centimeters', 'Position', p);
    hold(a, 'on');
end
