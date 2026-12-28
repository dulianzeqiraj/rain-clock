function M = rc_mc(G, V0, sto, al, d, C0, cin, Rfun, dt, nt, nr, keep, h0, obs, every)
%RC_MC  Monte Carlo solution of the flow and transport equations.
%   M = RC_MC(G, V0, STO, AL, D, C0, CIN, RFUN, DT, NT, NR, KEEP, H0, OBS, EVERY) marches
%   all realizations together. The flow takes one implicit step of DT days per recharge
%   value,
%       (sto*area/dt + A)*h(n+1) = sto*area/dt*h(n) + R(n+1)*src.
%   The transport is explicit, in substeps below the stability limit,
%       V dC/dt = sum over the faces of inflow*(Cup - C) + dispersion
%                 + recharge*(cin - C),   V = V0 + sto*area*h.
%   RFUN(k) returns the 1 x NR recharge rates (m/d) of step k. KEEP lists the steps at
%   which the ensemble mean and mean square are stored. The concentrations and heads of
%   the cells OBS are stored every EVERY steps. A field G.w (n x 1, m3/d) adds steady
%   sources: seepage of water of the concentration 0 where it is positive, wells where it
%   is negative.

    n = G.n;
    E0 = al / d - 0.5;
    stoA = sto .* G.area;
    if isscalar(stoA), stoA = repmat(stoA, n, 1); end
    Sd = stoA / dt;
    F = decomposition(spdiags(Sd, 0, n, n) + G.A, 'chol', 'lower');

    if size(h0, 2) == 1
        h = repmat(h0, 1, nr);
    else
        h = h0;
    end

    C = repmat(C0, 1, nr);
    w = 0;
    if isfield(G, 'w'), w = G.w; end
    wp = max(w, 0);

    toI = G.toI;
    toJ = G.toJ;
    Dt = G.D';
    Tf = G.Tf;
    src = G.src;

    nk = numel(keep);
    no = numel(obs);
    nst = floor(nt / every);

    M.keep = keep;
    M.mean = zeros(n, nk);
    M.sq = M.mean;
    M.hmean = M.mean;
    M.hsq = M.mean;
    M.first = M.mean;

    M.obs = obs;
    M.tobs = (1:nst) * every * dt;
    M.Cobs = zeros(no, nst, nr, 'single');
    M.hobs = M.Cobs;

    M.cumobs = zeros(nst, nr);
    M.cum = zeros(1, nr);
    M.nsub = 0;
    ik = 1;

    for k = 1:nt
        R = Rfun(k);
        h = F \ (Sd .* h + src * R + w);
        M.cum = M.cum + R * dt;
        Q = Tf .* (Dt * h);
        wJ = max(Q, 0) + E0 * abs(Q);
        wI = max(-Q, 0) + E0 * abs(Q);
        V = V0 + stoA .* h;
        out = toJ * wJ + toI * wI + src * R + wp;
        ns = max(1, ceil(1.05 * dt * max(max(out ./ V))));
        ds = dt / ns;
        M.nsub = M.nsub + ns;
        for s = 1:ns
            dC = Dt * C;   % C(I) - C(J)
            C = C + ds * (toJ * (wJ .* dC) - toI * (wI .* dC) + (src * R) .* ...
                (cin - C) - wp .* C) ./ V;
        end

        if ik <= nk && k == keep(ik)
            M.mean(:, ik) = mean(C, 2);
            M.sq(:, ik) = mean(C.^2, 2);
            M.hmean(:, ik) = mean(h, 2);
            M.hsq(:, ik) = mean(h.^2, 2);
            M.first(:, ik) = C(:, 1);
            ik = ik + 1;
        end

        if no > 0 && mod(k, every) == 0
            q = k / every;
            M.Cobs(:, q, :) = reshape(C(obs, :), [no 1 nr]);
            M.hobs(:, q, :) = reshape(h(obs, :), [no 1 nr]);
            M.cumobs(q, :) = M.cum;
        end
    end
end
