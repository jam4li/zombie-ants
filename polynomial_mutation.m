function pop = polynomial_mutation(pop, pm, eta_m, lb, ub)
%POLYNOMIAL_MUTATION  Polynomial mutation (Deb).
%
%   pm    : per-gene mutation probability (often 1/D)
%   eta_m : distribution index (typically 20)

    [N, D] = size(pop);

    for i = 1:N
        for j = 1:D
            if rand > pm
                continue;
            end

            y = pop(i, j);
            delta = ub(j) - lb(j);
            if delta < 1e-14
                continue;
            end

            delta1 = (y - lb(j)) / delta;
            delta2 = (ub(j) - y) / delta;
            rnd = rand;
            mutPow = 1.0 / (eta_m + 1.0);

            if rnd <= 0.5
                xy = 1.0 - delta1;
                val = 2.0 * rnd + (1.0 - 2.0 * rnd) * (xy^(eta_m + 1.0));
                deltaq = val^mutPow - 1.0;
            else
                xy = 1.0 - delta2;
                val = 2.0 * (1.0 - rnd) + 2.0 * (rnd - 0.5) * (xy^(eta_m + 1.0));
                deltaq = 1.0 - val^mutPow;
            end

            y = y + deltaq * delta;
            pop(i, j) = min(max(y, lb(j)), ub(j));
        end
    end
end
