function [C, lev] = rc_implicit(L, g, C0, dt, m, scheme)
%RC_IMPLICIT  Implicit time steps in the steady mean flow.
%   [C, LEV] = RC_IMPLICIT(L, G, C0, DT, M, SCHEME) takes M steps of DT days for dC/dt =
%   L*C + g. SCHEME is 'be' for backward Euler (default) or 'cn' for Crank-Nicolson. The
%   columns of LEV are the time levels 0 to M.

    if nargin < 6, scheme = 'be'; end
    n = numel(C0);
    C = C0;
    w = nargout > 1;

    if w
        lev = zeros(n, m + 1);
        lev(:, 1) = C0;
    end

    if strcmp(scheme, 'be')
        F = decomposition(speye(n) - dt * L, 'lu');

        for k = 1:m
            C = F \ (C + dt * g);
            if w, lev(:, k + 1) = C; end
        end
    else
        F = decomposition(speye(n) - 0.5 * dt * L, 'lu');

        for k = 1:m
            C = F \ (C + 0.5 * dt * (L * C) + dt * g);
            if w, lev(:, k + 1) = C; end
        end
    end
end
