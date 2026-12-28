function rc_e1_mc(sto, nr, years)
%RC_E1_MC  Monte Carlo solution of the test aquifer.
%   RC_E1_MC(STO, NR, YEARS) runs NR realizations of random recharge events over YEARS
%   years, with transient flow, the storage coefficient STO and daily steps. Writes
%   results/e1_mc_S<sto>.mat.

    P = rc_paths();
    S = rc_synthetic();
    G = S.G;
    rng(P.seed + 1, 'twister');
    nt = round(years * 365.25);
    keep = round([5 10 15] * 365.25);
    keep = keep(keep <= nt);
    [~, o1] = min((S.X - 712.5).^2 + (S.Y - 512.5).^2);
    [~, o2] = min((S.X - 1012.5).^2 + (S.Y - 512.5).^2);
    [~, o3] = min((S.X - 1512.5).^2 + (S.Y - 512.5).^2);
    [~, o4] = min((S.X - 12.5).^2 + (S.Y - 512.5).^2);
    t0 = tic;
    M = rc_mc(G, S.V, sto, S.al, S.d, S.C0, 0, rc_storms(S.lam, S.rbar, 1, nr), 1, nt, nr, ...
        keep, S.hbar, [o1 o2 o3 o4], 30);

    M.sto = sto;
    M.nr = nr;
    M.seconds = toc(t0);
    M.nt = nt;

    save(fullfile(P.res, sprintf('e1_mc_S%g.mat', sto)), '-struct', 'M', '-v7');
    fprintf('S = %g: %d realizations, %d days, %.1f substeps per day, %.0f s\n', sto, nr, ...
        nt, M.nsub / nt, M.seconds);
end
