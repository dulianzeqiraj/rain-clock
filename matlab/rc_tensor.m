function LR = rc_tensor(S, th, V)
%RC_TENSOR  Matrix of the rain dispersion.
%   LR = RC_TENSOR(S, TH, V) returns the matrix of
%       (1/w) div(w*(th/2)*v*v' grad c),   v = q/w,
%   on the rectangular grid of the test aquifer S. V is the water in the cells (m3) and w
%   = V/d^2 the water per unit area. The differences are central, on nine points, with no
%   dispersive flux through the outer boundary.

    ny = S.ny;
    nx = S.nx;
    n = S.n;
    d = S.d;
    id = reshape(1:n, ny, nx);
    nfx = ny * (nx - 1);
    w = reshape(V, ny, nx) / d^2;

    qx = reshape(S.Qbar(1:nfx), ny, nx - 1) / d;
    qy = reshape(S.Qbar(nfx + 1:end), ny - 1, nx) / d;   % m2/d
    QY = [zeros(1, nx); qy; zeros(1, nx)];   % flow through the y-faces with the closed sides
    QX = [zeros(ny, 1), qx, qx(:, end)];

    % x-faces: the exchange (m3/d) is (th/2) qx (qx dc/dx + qy dc/dy) / w times the length d of
    % the face
    qyf = 0.25 * (QY(1:ny, 1:nx - 1) + QY(2:ny + 1, 1:nx - 1) + QY(1:ny, 2:nx) + ...
        QY(2:ny + 1, 2:nx));
    wf = 0.5 * (w(:, 1:nx - 1) + w(:, 2:nx));
    a = id(:, 1:nx - 1);
    b = id(:, 2:nx);
    up = [2:ny, ny];
    dn = [1, 1:ny - 1];
    hy = d * (up - dn)';
    kx = 0.5 * th * qx .* qx ./ wf;
    ky = 0.5 * th * qx .* qyf ./ wf * d ./ (2 * hy);
    [r1, c1, w1] = pairs(a, b, {b, kx; a, -kx; id(up, 1:nx - 1), ky; id(up, 2:nx), ky; ...
        id(dn, 1:nx - 1), -ky; id(dn, 2:nx), -ky});

    % y-faces
    qxf = 0.25 * (QX(1:ny - 1, 1:nx) + QX(2:ny, 1:nx) + QX(1:ny - 1, 2:nx + 1) + ...
        QX(2:ny, 2:nx + 1));
    wf = 0.5 * (w(1:ny - 1, :) + w(2:ny, :));
    a = id(1:ny - 1, :);
    b = id(2:ny, :);
    rt = [2:nx, nx];
    lf = [1, 1:nx - 1];
    hx = d * (rt - lf);
    ky = 0.5 * th * qy .* qy ./ wf;
    kx = 0.5 * th * qy .* qxf ./ wf * d ./ (2 * hx);
    [r2, c2, w2] = pairs(a, b, {b, ky; a, -ky; id(1:ny - 1, rt), kx; id(2:ny, rt), kx; ...
        id(1:ny - 1, lf), -kx; id(2:ny, lf), -kx});
    W = sparse([r1; r2], [c1; c2], [w1; w2], n, n);
    if max(abs(sum(W, 1))) > 1e-9 * max(abs(diag(W)))
        error('rc:tensor', 'the rain dispersion does not conserve the mass');
    end
    LR = spdiags(1 ./ V, 0, n, n) * W;
end

function [r, c, w] = pairs(a, b, T)
% entries of the exchange sum(T{q,2}*c(T{q,1})) that enters the cells A and leaves the cells B

    m = size(T, 1);
    r = cell(2 * m, 1);
    c = r;
    w = r;

    for q = 1:m
        r{2 * q - 1} = a(:);
        r{2 * q} = b(:);
        c{2 * q - 1} = T{q, 1}(:);
        c{2 * q} = T{q, 1}(:);
        w{2 * q - 1} = T{q, 2}(:);
        w{2 * q} = -T{q, 2}(:);
    end

    r = cell2mat(r);
    c = cell2mat(c);
    w = cell2mat(w);
end
