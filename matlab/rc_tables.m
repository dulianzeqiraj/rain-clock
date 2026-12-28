function rc_tables()
%RC_TABLES  Tables 2 to 6 of the paper.
%   RC_TABLES takes them from the stored results with the digits of the paper and writes
%   results/table_2.csv to table_6.csv.

    P = rc_paths();
    J = @(n) jsondecode(fileread(fullfile(P.res, [n '.json'])));
    out = @(k, T) writecell(T, fullfile(P.res, sprintf('table_%d.csv', k)));
    pc = @(m) compose('%.1f', 100 * reshape(m', 1, []));
    q = @(s, m) [{s}, pc(m)];
    rng2 = @(v) sprintf('%.2f to %.2f', min(v), max(v));

    % Table 2: error of the expected concentration in the test aquifer (%), S = 0.001 and
    % 0.1, after 5, 10 and 15 years
    A = J('e1_det');
    B = J('e1_same');
    head = compose('S=%g, %d yr', [repelem(A.sto', 3); repmat(A.years', 1, 2)]')';
    out(2, [{'Input'}, head; ...
        q('Mean recharge', A.err_mean_input); ...
        q('Best of all recharge series', A.best_series); ...
        q('Rain dispersion', A.err_tensor); ...
        q('Equation of the mean', A.err_exact); ...
        q('Implicit steps', A.err_be); ...
        q('One run, Gamma clock', A.err_lag); ...
        q('Same rain, one run', B.err_same); ...
        q('Sampling', B.sampling)]);

    % Table 3: river and well (%), after 5 and 10 years
    A = J('e6_mixed');
    out(3, [{'Input', '5 yr', '10 yr'}; ...
        q('Mean recharge', A.err_mean_input'); ...
        q('Dispersion of the whole velocity', A.err_tensor_all'); ...
        q('Rain dispersion', A.err_tensor_rain'); ...
        q('Equation of the mean', A.err_closed'); ...
        q('Same rain, events at once', A.err_same'); ...
        q('Sampling', A.sampling')]);

    % Table 4: arrival times in the unconfined strip (yr) and decay for mu*T = 2
    A = J('e4_unconfined');
    B = J('e4_backward');
    j = find(A.decay_muT == 2);
    n = numel(A.K);
    X = [A.K, A.memory_yr, A.T_steady, A.T_mean, B.mean_rule, A.T_sd, A.sd_law, B.sd, ...
        A.decay_mc(:, j), B.decay_rule(:, j), A.decay_steady(:, j)];
    f = {'%g', '%.1f', '%.2f', '%.2f', '%.2f', '%.2f', '%.2f', '%.2f', '%.3f', '%.3f', '%.3f'};
    T = cell(n, 11);

    for i = 1:n
        for k = 1:11
            T{i, k} = sprintf(f{k}, X(i, k));
        end
    end

    out(4, [{'K', 'Memory', 'T steady', 'E T, Monte Carlo', 'E T, Eq. (30)', ...
        'SD T, Monte Carlo', 'SD T, Eq. (30)', 'SD T, Eq. (31)', ...
        'Decay, Monte Carlo', 'Decay, Eq. (32)', 'Decay, mean recharge'}; T]);

    % Table 5: deterministic series for the flow model of Fushe-Kuqe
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

    out(5, [{'S', 'Memory', 'n_j', 'b_j', 'Average year', 'One cosine', 'All cosines'}; T]);

    % Table 6: inputs of the model of Fushe-Kuqe; the two values belong to the variance time
    % from single years and from blocks of three years
    A = J('fk_transport');
    t = [A.theta1, A.theta3];
    two = @(g, v) sprintf([g ' or ' g], v);
    out(6, {'Mean recharge (mm/yr)', sprintf('%.0f', A.rbar_mm); ...
        'Time step (d)', two('%.0f', 365.25 * t); ...
        'Additional dispersivity, median cell (m)', ...
        two('%.0f', [A.alphaR1_q(2), A.alphaR3_q(2)]); ...
        'Variance time (yr)', two('%.2f', t); ...
        'Decay rate for a half-life of one year (%)', ...
        two('%.0f', 100 ./ (1 + 0.5 * log(2) * t))});
end
