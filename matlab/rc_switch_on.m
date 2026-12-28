function U = rc_switch_on(G, sto, rbar, dt, nt, cells, faces)
%RC_SWITCH_ON  One run with the mean recharge switched on.
%   U = RC_SWITCH_ON(G, STO, RBAR, DT, NT, CELLS, FACES) switches the mean recharge on at
%   t = 0 over an aquifer at rest (h = 0) and takes NT steps of DT days,
%       (sto*area/dt + A)*h(n+1) = sto*area/dt*h(n) + rbar*src.
%   For recharge without memory (independent events) the run gives at every point the mean
%   head h(inf), the variance of the head, theta * int (dh/du)^2 du, and the variance of
%   the flow accumulated over t, theta * int_0^t Q(u)^2 du.
%
%   U.varh and U.varhc hold the integral of (dh/du)^2, for all cells up to the end and
%   accumulated at CELLS (numel x nt). U.cumQ2 holds the integral of Q(u)^2 for FACES
%   (numel x nt). U.h and U.Q are the final state.

    n = G.n;
    stoA = sto .* G.area;
    if isscalar(stoA), stoA = repmat(stoA, n, 1); end
    F = decomposition(spdiags(stoA / dt, 0, n, n) + G.A, 'chol', 'lower');

    h = zeros(n, 1);
    U.varh = zeros(n, 1);
    U.varhc = zeros(numel(cells), nt);
    U.cumQ2 = zeros(numel(faces), nt);

    a = 0;
    I = G.I(faces);
    J = G.J(faces);
    Tf = G.Tf(faces);

    for k = 1:nt
        hn = F \ (stoA / dt .* h + rbar * G.src);
        U.varh = U.varh + ((hn - h) / dt).^2 * dt;
        h = hn;
        U.varhc(:, k) = U.varh(cells);
        q = Tf .* (h(I) - h(J));
        a = a + q.^2 * dt;
        U.cumQ2(:, k) = a;
    end

    U.h = h;
    U.Q = G.Tf .* (G.D' * h);
    U.t = (1:nt) * dt;
end
