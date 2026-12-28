function rc_numbers()
%RC_NUMBERS  Numbers of the article against the stored results.
%   RC_NUMBERS() evaluates the expressions in results/numbers_used.csv. In them R is the
%   result file named in the first column. The value is written in the format of the third
%   column and compared with the number printed in the article. Two entries are run times;
%   they change when the calculations are repeated.

    P = rc_paths();
    T = readmatrix(fullfile(P.res, 'numbers_used.csv'), 'OutputType', 'string', ...
        'Delimiter', ',', 'NumHeaderLines', 1);
    bad = 0;

    for k = 1:size(T, 1)
        if k == 1 || T(k, 1) ~= T(k - 1, 1)
            R = jsondecode(fileread(fullfile(P.res, T(k, 1) + ".json")));
        end

        f = str2func("@(R) " + T(k, 2));
        s = sprintf(T(k, 3), f(R));

        if s ~= T(k, 4)
            bad = bad + 1;
            fprintf('%s: %s gives %s, printed %s\n', T(k, 1), T(k, 2), s, T(k, 4));
        end
    end

    fprintf('%d numbers checked, %d different\n', size(T, 1), bad);
end
