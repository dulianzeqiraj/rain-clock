function rc_tables()
%RC_TABLES  Tables 3 and 4 of the paper.
%   RC_TABLES takes the numbers from the stored results with the digits of the paper and
%   writes results/table_3.csv and table_4.csv. Tables 1 and 2 are written by hand.

    P = rc_paths();
    J = @(n) jsondecode(fileread(fullfile(P.res, [n '.json'])));
    out = @(k, T) writecell(T, fullfile(P.res, sprintf('table_%d.csv', k)));
    rng2 = @(v) sprintf('%.2f to %.2f', min(v), max(v));

    % Table 3: deterministic series for the flow model of Fushe-Kuqe
    A = J('fk_heads');
    n = numel(A.sto);
    r = @(M, i) rng2(M(i, :));
    T = cell(n, 7);

    for i = 1:n
        T{i, 1} = sprintf('%g', A.sto(i));
        T{i, 2} = sprintf('%.2f', A.memory_yr(i));
        T{i, 3} = strjoin(compose('%d', A.periods{i}(:)'), ', ');
        T{i, 4} = strjoin(compose('%.2f', A.amps{i}(:)'), ', ');
        T{i, 5} = r(A.ratio_avgyear, i);
        T{i, 6} = '';
        if A.J(i) > 1, T{i, 6} = r(A.ratio_one, i); end
        T{i, 7} = r(A.ratio_series, i);
    end

    out(3, [{'S', 'Memory', 'n_j', 'b_j', 'Average year', 'One cosine', 'All cosines'}; T]);

    % Table 4: inputs of the model of Fushe-Kuqe; the two values belong to the variance time
    % from single years and from blocks of three years
    A = J('fk_transport');
    t = [A.theta1, A.theta3];
    two = @(g, v) sprintf([g ' or ' g], v);
    out(4, {'Mean recharge (mm/yr)', sprintf('%.0f', A.rbar_mm); ...
        'Additional dispersivity, median cell (m)', ...
        two('%.0f', [A.alphaR1_q(2), A.alphaR3_q(2)]); ...
        'Variance time (yr)', two('%.2f', t); ...
        'Standard deviation of an arrival after a century (yr)', ...
        two('%.1f', sqrt(100 * t))});
end
