function rc_minus(a)
%RC_MINUS  True minus signs in the tick labels.
%   RC_MINUS(A) replaces the hyphen in front of negative tick labels of the axes A.

    for d = 'XY'
        t = a.([d 'Tick']);
        if any(t < 0) && strcmp(a.([d 'Scale']), 'linear') && ...
            strcmp(a.([d 'TickLabelMode']), 'auto')
            a.([d 'Tick']) = t;
            a.([d 'TickLabel']) = strrep(compose('%g', t(:)), '-', char(8722));
        end
    end
end
