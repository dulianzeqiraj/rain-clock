function R = rc_e5_theta()
%RC_E5_THETA  Sampling error of the variance time.
%   R = RC_E5_THETA() estimates theta from M annual totals of recharge (Gamma distributed,
%   independent years) and from blocks of B years. Writes results/e5_theta.mat and .json.

    P = rc_paths();
    rng(P.seed + 50, 'twister');
    nr = 20000;
    R.cv = [0.2 0.4 0.6];
    R.m = [10 20 30 45 60 100 200];
    R.nr = nr;

    p = ((1:2e5)' - 0.5) / 2e5;

    for a = 1:numel(R.cv)
        g = gammaincinv(p, 1 / R.cv(a)^2) * R.cv(a)^2;
        th = R.cv(a)^2;

        for j = 1:numel(R.m)
            x = g(randi(numel(g), R.m(j), nr));
            e = var(x) ./ mean(x).^2 / th;

            R.se(a, j) = std(e);
            R.bias(a, j) = mean(e) - 1;
            s = sort(e);
            R.q(a, j, :) = s(round([0.05 0.5 0.95] * nr));

            if R.m(j) == 45
                for B = 1:5
                    k = floor(45 / B);
                    y = squeeze(sum(reshape(x(1:k * B, :), B, k, nr), 1));
                    eb = var(y) ./ (B * mean(x).^2) / th;
                    R.se_block(a, B) = std(eb);
                end
            end
        end
    end

    R.law = sqrt(2 ./ (R.m - 1));
    disp(R.se);
    disp(R.law);
    disp(R.se_block);
    save(fullfile(P.res, 'e5_theta.mat'), '-struct', 'R', '-v7');
    rc_write_json('e5_theta.json', R);
end
