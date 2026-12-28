function [s, Cs] = rc_steady_run(L, g, C0, smax, dout)
%RC_STEADY_RUN  Transport in the steady mean flow.
%   [S, CS] = RC_STEADY_RUN(L, G, C0, SMAX, DOUT) solves dC/ds = L*C + g with small steps
%   of the fourth-order Runge-Kutta method. The columns of CS are the fields at S = 0,
%   DOUT, 2*DOUT, and so on up to SMAX (d).

    lim = 1.2 / full(max(abs(diag(L))));   % half of the real stability interval of the scheme
    m = ceil(dout / lim);
    h = dout / m;
    no = ceil(smax / dout);

    s = (0:no) * dout;
    Cs = zeros(numel(C0), no + 1);
    Cs(:, 1) = C0;
    C = C0;

    for k = 1:no
        for q = 1:m
            k1 = L * C + g;
            k2 = L * (C + 0.5 * h * k1) + g;
            k3 = L * (C + 0.5 * h * k2) + g;
            k4 = L * (C + h * k3) + g;

            C = C + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        end

        Cs(:, k + 1) = C;
    end
end
