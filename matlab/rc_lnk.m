function Y = rc_lnk(ny, nx, d, ell, s2)
%RC_LNK  Gaussian random field.
%   Y = RC_LNK(NY, NX, D, ELL, S2) returns NY x NX values of a Gaussian field with the
%   variance S2 and the correlation exp(-r/ell) on cells of the size D. It uses the FFT on
%   a larger periodic grid. The few negative eigenvalues of the embedding are set to zero.

    my = 2 * ny + 2 * ceil(4 * ell / d);
    mx = 2 * nx + 2 * ceil(4 * ell / d);
    y = min(0:my - 1, my - (0:my - 1)) * d;
    x = min(0:mx - 1, mx - (0:mx - 1)) * d;
    [X, Yy] = meshgrid(x, y);
    S = max(real(fft2(exp(-hypot(X, Yy) / ell))), 0);
    Z = fft2(randn(my, mx)) .* sqrt(S);
    F = real(ifft2(Z));
    Y = sqrt(s2) * F(1:ny, 1:nx);
end
