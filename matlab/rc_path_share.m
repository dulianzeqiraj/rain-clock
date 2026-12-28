function [u, f] = rc_path_share(S, sto, w, x0, y0, tmax)
%RC_PATH_SHARE  Share of the rain in the motion along a path.
%   [U, F] = RC_PATH_SHARE(S, STO, W, X0, Y0, TMAX) returns f(u), the time that a water
%   particle gains if a unit of time more of mean recharge falls at the time U before its
%   arrival at (X0, Y0). It comes from one run of the adjoint of the flow equation,
%   backward in time along the steady path, with the particle as a moving source. S is the
%   test aquifer of RC_SYNTHETIC, STO the storage coefficient, W (m, n x 1) the water in
%   the column. The steps are 5 days, up to TMAX (d).

    dt = 5;
    G = S.G;
    n = S.n;
    N = round(tmax / dt);
    u = (0:N)' * dt;
    f = zeros(N + 1, 1);

    P = struct('d', S.d, 'nx', S.nx, 'ny', S.ny, 'w', w, 'nf', G.nf, 'm', S.ny * (S.nx - 1));
    P.Qx = [zeros(P.ny, 1), reshape(S.Qbar(1:P.m), P.ny, P.nx - 1), zeros(P.ny, 1)];
    P.Qy = [zeros(1, P.nx); reshape(S.Qbar(P.m + 1:end), P.ny - 1, P.nx); zeros(1, P.nx)];

    % outflow to the river
    P.Qx(:, end) = P.Qx(:, end - 1) + S.rbar * S.d^2 + P.Qy(1:P.ny, end) - ...
        P.Qy(2:P.ny + 1, end);

    Sd = sto * G.area / dt;
    F = decomposition(spdiags(Sd, 0, n, n) + G.A, 'chol', 'lower');
    K = G.D * spdiags(G.Tf, 0, G.nf, G.nf);
    psi = zeros(n, 1);
    X = x0;
    Y = y0;

    for k = 2:N + 1
        % middle of the step
        [vx, vy] = velocity(P, X, Y);
        [vx, vy, c, j] = velocity(P, X - 0.5 * dt * vx, Y - 0.5 * dt * vy);

        r = Sd .* psi + K * c;
        r(j) = r(j) - sto / w(j);
        psi = F \ r;
        f(k) = S.rbar * (G.src' * psi);
        X = X - dt * vx;
        Y = Y - dt * vy;
    end
end

function [vx, vy, c, j] = velocity(P, X, Y)
% velocity at a point, linear between the faces of its cell J; weights C of these faces in the
% relative change of the flow

    ny = P.ny;
    d = P.d;
    ix = min(max(floor(X / d), 0), P.nx - 1);
    iy = min(max(floor(Y / d), 0), ny - 1);
    a = X / d - ix;
    b = Y / d - iy;
    j = ix * ny + iy + 1;

    qx = (1 - a) * P.Qx(iy + 1, ix + 1) + a * P.Qx(iy + 1, ix + 2);
    qy = (1 - b) * P.Qy(iy + 1, ix + 1) + b * P.Qy(iy + 2, ix + 1);
    vx = qx / (d * P.w(j));
    vy = qy / (d * P.w(j));
    if nargout < 3, return; end
    c = zeros(P.nf, 1);
    s = qx^2 + qy^2;
    e = P.m + ix * (ny - 1) + iy;
    if ix > 0, c((ix - 1) * ny + iy + 1) = (1 - a) * qx / s; end
    if ix < P.nx - 1, c(ix * ny + iy + 1) = a * qx / s; end
    if iy > 0, c(e) = (1 - b) * qy / s; end
    if iy < ny - 1, c(e + 1) = b * qy / s; end
end
