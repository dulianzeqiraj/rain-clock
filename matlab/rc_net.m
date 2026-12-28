function G = rc_net(n, I, J, Tf, ib, cb, area, rho)
%RC_NET  Finite-volume network of a depth-averaged aquifer.
%   G = RC_NET(N, I, J, TF, IB, CB, AREA, RHO) joins the cells 1 to N of the plan area
%   AREA (m2, scalar or n x 1). The faces lie between the cells I and J and have the
%   conductance TF (m2/d). The cells IB are linked with the conductance CB (m2/d) to a
%   boundary held at the head 0. RHO (n x 1) is the pattern of the recharge: cell i
%   receives R(t)*rho(i)*area(i). The steady flow equation is G.A*h = rhs, and the flow
%   through the faces (m3/d, from I to J) is Q = G.Tf.*(G.D'*h).

    nf = numel(I);

    G.n = n;
    G.nf = nf;
    G.I = I(:);
    G.J = J(:);
    G.Tf = Tf(:);
    G.ib = ib(:);
    G.cb = cb(:);

    if isscalar(area), area = repmat(area, n, 1); end
    G.area = area;
    G.rho = rho(:);
    G.toI = sparse(G.I, 1:nf, 1, n, nf);
    G.toJ = sparse(G.J, 1:nf, 1, n, nf);
    G.D = G.toI - G.toJ;
    G.A = G.D * spdiags(G.Tf, 0, nf, nf) * G.D' + sparse(G.ib, G.ib, G.cb, n, n);
    G.src = G.rho .* G.area;
end
