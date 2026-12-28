function M = rc_fk_flow()
%RC_FK_FLOW  Flow model of the coastal sector of Fushe-Kuqe.
%   M = RC_FK_FLOW() returns the flow and transport model for one parameter set of the
%   areal model of the aquifer (FKCL_*). The steady flow solves
%       div(K grad phi) + r = 0
%   on cells of 0.25 km, with the discharge potential phi of Strack (m2), phi = 0 at the
%   shoreline and no flow elsewhere. The parameters are the weighted medians of the
%   calibrated ensemble; for the zone multipliers of ln K they are the weighted means. The
%   pore volume counts the fresh water above the interface in the gravel fraction of the
%   thickness.

    P = rc_paths();
    C = rc_fk_config();
    D = fkcl_read_data(C);
    m = fkcl_model_init(C, D);

    Pr = fkcl_prior(m, 20000, 'stored');
    W = load(fullfile(P.res, 'fk_posterior_weights.mat'));
    w = W.w;
    p.theta = (w' * Pr.theta)';
    nm = {'R', 'eta', 'b_c', 'b_e', 'L_B', 'ground', 'w', 'Cl_s'};
    for q = 1:numel(nm)
        [x, i] = sort(Pr.(nm{q}));
        c = cumsum(w(i));
        p.(nm{q}) = x(find(c >= 0.5, 1));
    end
    o = fkcl_model_run(m, p);
    M = rc_fk_net(m, p, o);

    M.m = m;
    M.p = p;
    M.o = o;
    M.w = w;
    M.Pr = Pr;
    M.S = W.S;
    M.C = C;
end
