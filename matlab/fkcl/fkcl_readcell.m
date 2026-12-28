function Cc = fkcl_readcell(C, sheet)
%FKCL_READCELL  One worksheet of the Fushe-Kuqe workbook as a cell array.
%
%   Cc = FKCL_READCELL(C, sheet) reads the sheet. Empty cells become [] and text
%   becomes char.

    Cc = readcell(C.xlsx, 'Sheet', sheet);

    for k = 1:numel(Cc)
        v = Cc{k};
        if (isobject(v) && ismissing(v)) || (isnumeric(v) && isempty(v))
            Cc{k} = [];
        elseif isstring(v)
            Cc{k} = char(v);
        end
    end
end
