function R = rc_fk_param(nd)
%RC_FK_PARAM  Travel times under the uncertainty of the parameters.
%   R = RC_FK_PARAM(ND) draws ND members from the calibrated ensemble and computes the
%   mean age of the water at the wells and the mean time to the sea from the patch. Writes
%   results/fk_param.mat and .json.

    P = rc_paths();
    yr = 365.25;
    M = rc_fk_flow();
    m = M.m;
    [names, wc] = rc_fk_wells(M);
    rng(P.seed + 70, 'twister');

    T = load(fullfile(P.res, 'fk_mc.mat'), 'patch');
    [~, pc] = min((M.cx - T.patch(1)).^2 + (M.cy - T.patch(2)).^2);
    c = cumsum(M.w);
    u = ((1:nd)' - rand) / nd;
    ix = arrayfun(@(z) find(c >= z, 1), u);   % systematic resampling

    A = zeros(nd, numel(wc));
    E = A;
    Ep = zeros(nd, 1);
    r = Ep;

    for i = 1:nd
        p = fkcl_member(M.Pr, ix(i));
        N = rc_fk_net(m, p, fkcl_model_run(m, p));
        L = rc_transport(N.G, N.Q, N.rbar, N.V, N.d / 2, N.d, 0);
        a = -(L \ ones(N.n, 1)) / yr;
        Lc = spdiags(N.V, 0, N.n, N.n) * L * spdiags(1 ./ N.V, 0, N.n, N.n);
        e = -(Lc' \ ones(N.n, 1)) / yr;

        A(i, :) = a(wc);
        E(i, :) = e(wc);
        Ep(i) = e(pc);
        r(i) = N.rbar * yr * 1000;
    end

    q = [0.05 0.5 0.95];
    f = @(x) interp1(((1:nd)' - 0.5) / nd, sort(x), q);
    R = struct('names', {names}, 'A', A, 'E', E, 'Ep', Ep, 'r', r, 'age_q', f(A), ...
        'sea_q', f(E), 'patch_q', f(Ep), 'nd', nd, 'dist', M.dist(wc));

    % relative standard deviation left by the parameters, and the travel time at which the rain,
    % sqrt(theta/T), weighs as much
    F = load(fullfile(P.res, 'fk_transport.mat'), 'theta1', 'theta3');
    R.eps = (R.age_q(3, :) - R.age_q(1, :)) ./ (2 * 1.645 * R.age_q(2, :));
    R.t_equal = [F.theta1; F.theta3] ./ R.eps.^2;

    % relative standard deviation that the rain leaves in the median age
    R.rain_share = sqrt([F.theta1; F.theta3] ./ R.age_q(2, :));
    save(fullfile(P.res, 'fk_param.mat'), '-struct', 'R', '-v7');
    J = rmfield(R, {'A', 'E', 'Ep', 'r'});
    J.r_q = f(r);
    rc_write_json('fk_param.json', J);
end
