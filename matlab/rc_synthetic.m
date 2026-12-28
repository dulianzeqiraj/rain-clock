function S = rc_synthetic()
%RC_SYNTHETIC  Test aquifer.
%   S = RC_SYNTHETIC() returns a rectangle between a divide (x = 0) and a river (x = Lx,
%   head 0) with a random transmissivity, its steady mean flow and the initial plume.

    P = rc_paths();
    rng(P.seed);
    S.Lx = 2000;   % length, m
    S.Ly = 1000;   % width, m
    S.d = 25;      % size of a cell, m

    S.nx = S.Lx / S.d;
    S.ny = S.Ly / S.d;
    n = S.nx * S.ny;
    S.n = n;

    S.Tg = 200;            % geometric mean of T, m2/d
    S.s2 = 1;              % variance of ln T
    S.ell = 100;           % correlation length of ln T, m
    S.nb = 5;              % porosity 0.25 times thickness 20 m
    S.al = 12.5;           % dispersivity, m
    S.rbar = 1e-3;         % mean recharge, m/d (365 mm/yr)
    S.lam = 4 / 365.25;    % recharge events per day (4 per year)
    S.theta = 2 / S.lam;   % variance time of exponential events, d
    T = S.Tg * exp(rc_lnk(S.ny, S.nx, S.d, S.ell, S.s2));
    id = reshape(1:n, S.ny, S.nx);
    I = [reshape(id(:, 1:end - 1), [], 1); reshape(id(1:end - 1, :), [], 1)];
    J = [reshape(id(:, 2:end), [], 1); reshape(id(2:end, :), [], 1)];
    Tf = 2 ./ (1 ./ T(I) + 1 ./ T(J));
    ib = id(:, end);
    cb = 2 * T(ib);
    S.T = T;
    S.G = rc_net(n, I, J, Tf, ib, cb, S.d^2, ones(n, 1));
    S.x = ((1:S.nx) - 0.5) * S.d;
    S.y = ((1:S.ny)' - 0.5) * S.d;
    [X, Y] = meshgrid(S.x, S.y);
    S.C0 = double(X(:) > 200 & X(:) < 400 & Y(:) > 350 & Y(:) < 650);
    S.X = X(:);
    S.Y = Y(:);
    S.V = repmat(S.nb * S.d^2, n, 1);
    S.hbar = S.G.A \ (S.rbar * S.G.src);
    S.Qbar = S.G.Tf .* (S.G.D' * S.hbar);
    [S.L, S.g] = rc_transport(S.G, S.Qbar, S.rbar, S.V, S.al, S.d, 0);
end
