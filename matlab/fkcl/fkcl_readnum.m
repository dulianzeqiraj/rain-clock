function M = fkcl_readnum(file)
%FKCL_READNUM  Numeric CSV file with one header line.

    M = readmatrix(file, 'NumHeaderLines', 1);
end
