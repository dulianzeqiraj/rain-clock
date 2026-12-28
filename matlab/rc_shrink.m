function rc_shrink(f, q)
%RC_SHRINK  Scale the layout of a figure.
%   RC_SHRINK(F, Q) scales the axes, colour bars and legends of the figure F by the factor
%   Q. The text keeps its size, so it becomes larger against the picture.

    ax = findall(f, 'Type', 'axes');
    cb = findall(f, 'Type', 'colorbar');
    lg = findall(f, 'Type', 'legend', 'Location', 'none');
    tx = findall(f, 'Type', 'text', 'Units', 'centimeters');

    o = [num2cell(ax(:)); num2cell(cb(:)); num2cell(lg(:))];
    p = cell(size(o));
    t = cell(numel(tx), 1);

    for i = 1:numel(o)
        o{i}.Units = 'centimeters';
        p{i} = o{i}.Position;
    end

    for i = 1:numel(tx), t{i} = tx(i).Position; end
    s = q * f.Position(3:4);
    set(f, 'Position', [f.Position(1:2) s], 'PaperSize', s, 'PaperPosition', [0 0 s]);
    for i = 1:numel(o), o{i}.Position = q * p{i}; end
    for i = 1:numel(tx), tx(i).Position = [q * t{i}(1:2) t{i}(3)]; end
end
