function [L, g] = rc_transport(G, Q, r, V, al, d, cin)
%RC_TRANSPORT  Matrix of the transport equation.
%   [L, G] = RC_TRANSPORT(G, Q, R, V, AL, D, CIN) returns dC/dt = L*C + g for the face
%   flows Q (m3/d) and the recharge R (m/d). V (n x 1) is the pore volume of the cells
%   (m3), AL the dispersivity (m), D the cell size (m), CIN the concentration of the
%   recharge (scalar or n x 1). The water through a face carries the upstream
%   concentration and a dispersive exchange (al/d - 1/2)*|Q|. Together they are central
%   differences with the dispersivity al, positive for al >= d/2. Every coefficient is
%   homogeneous of degree one in the flow, as mechanical dispersion is.

    E = (al / d - 0.5) * abs(Q);
    if any(E < -1e-12)
        error('rc:transport', 'the dispersivity must be at least half a cell');
    end
    toJ = max(Q, 0) + E;
    toI = max(-Q, 0) + E;
    n = G.n;
    R = r * G.src;
    dg = accumarray(G.J, toJ, [n 1]) + accumarray(G.I, toI, [n 1]) + R;
    W = sparse([G.J; G.I; (1:n)'], [G.I; G.J; (1:n)'], [toJ; toI; -dg], n, n);
    L = spdiags(1 ./ V(:), 0, n, n) * W;
    g = R .* cin ./ V(:);
end
