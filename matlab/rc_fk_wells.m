function [names, idx] = rc_fk_wells(M)
%RC_FK_WELLS  Wells of the coastal section.
%   [NAMES, IDX] = RC_FK_WELLS(M) returns the names of the wells and the numbers of their
%   valid cells, from their coordinates on the maps of the aquifer (km from the south-west
%   corner of the polygon).

    names = {'341', '503', 'P6', '340', 'P8', '345', 'P10', '388', '505', 'P12', 'P17'};
    xy = [2.71 33.64; 1.97 32.68; 2.31 37.35; 4.38 35.55; 4.21 37.09; 2.00 29.33; ...
        5.54 36.22; 3.77 30.61; 4.61 30.31; 6.98 36.12; 8.47 35.55];
    idx = zeros(1, numel(names));
    for j = 1:numel(names)
        [~, idx(j)] = min((M.cx - xy(j, 1)).^2 + (M.cy - xy(j, 2)).^2);
    end
end
