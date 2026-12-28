function D = fkcl_read_data(C)
%FKCL_READ_DATA  Read the sheets of Fushe_Kuqe_All_Data.xlsx that the chloride model uses.
%
%   D = FKCL_READ_DATA(C) returns
%     D.B        aquifer polygon, Gauss-Krueger [m] (3411 x 2)
%     D.wells    struct of column vectors: X, Y [m], K [m/d] and depth (Piezometric_Level_m,
%                read as the DRASTIC depth to the aquifer top [m])
%     D.shore    shoreline per model row [y_km shore_x_km] (derived/shoreline_rows.csv)
%     D.coast    shoreline polyline [segment x_km y_km] (derived/shoreline_polyline.csv)
%     D.x0, D.y0 origin of the local km coordinates (south-west corner of the polygon)

    S3 = fkcl_readcell(C, '3_Boundary_Coords');
    B = cell2num(S3(2:end, 2:3));
    D.B = B(all(isfinite(B), 2), :);
    D.x0 = min(D.B(:, 1));
    D.y0 = min(D.B(:, 2));

    S2 = fkcl_readcell(C, '2_All_Wells');
    hdr = cellfun(@char, S2(1, :), 'UniformOutput', false);
    col = @(name) find(strcmp(hdr, name), 1);
    body = S2(2:end, :);
    body = body(~cellfun(@isempty, body(:, 1)), :);
    W.X = cell2num(body(:, col('X_GaussKruger')));
    W.Y = cell2num(body(:, col('Y_GaussKruger')));
    W.K = cell2num(body(:, col('K_m_per_day')));
    W.depth = cell2num(body(:, col('Piezometric_Level_m')));
    D.wells = W;

    D.shore = fkcl_readnum(fullfile(C.derived, 'shoreline_rows.csv'));
    D.coast = fkcl_readnum(fullfile(C.derived, 'shoreline_polyline.csv'));
end

function v = cell2num(c)
% numbers of a cell array, NaN where there is none

    v = nan(size(c));

    for k = 1:numel(c)
        x = c{k};
        if isnumeric(x) && ~isempty(x)
            v(k) = double(x);
        elseif ischar(x)
            v(k) = str2double(x);
        end
    end
end
