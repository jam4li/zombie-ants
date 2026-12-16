function offspring = sbx_crossover(parents, pc, eta_c, lb, ub)
%SBX_CROSSOVER  Simulated Binary Crossover (Deb & Agrawal).
%
%   parents : (nParents x D), even number of rows preferred
%   pc      : crossover probability
%   eta_c   : distribution index (typically 15--20)

    [nParents, D] = size(parents);
    if mod(nParents, 2) == 1
        parents = parents(1:end-1, :);
        nParents = nParents - 1;
    end

    offspring = parents;
    nPairs = nParents / 2;

    for p = 1:nPairs
        i1 = 2*p - 1;
        i2 = 2*p;

        if rand > pc
            continue;
        end

        p1 = parents(i1, :);
        p2 = parents(i2, :);
        c1 = p1;
        c2 = p2;

        for j = 1:D
            if rand > 0.5 || abs(p1(j) - p2(j)) < 1e-14
                continue;
            end

            y1 = min(p1(j), p2(j));
            y2 = max(p1(j), p2(j));

            % Child 1
            beta = sbx_beta(y1, y2, lb(j), ub(j), eta_c, true);
            c1(j) = 0.5 * ((y1 + y2) - beta * (y2 - y1));

            % Child 2
            beta = sbx_beta(y1, y2, lb(j), ub(j), eta_c, false);
            c2(j) = 0.5 * ((y1 + y2) + beta * (y2 - y1));
        end

        offspring(i1, :) = min(max(c1, lb), ub);
        offspring(i2, :) = min(max(c2, lb), ub);
    end
end

function beta = sbx_beta(y1, y2, low, up, eta, forFirst)
    randu = rand;
    if forFirst
        beta = 1.0 + (2.0 * (y1 - low) / (y2 - y1));
    else
        beta = 1.0 + (2.0 * (up - y2) / (y2 - y1));
    end

    alpha = 2.0 - beta^(-(eta + 1.0));
    if randu <= 1.0 / alpha
        betaq = (randu * alpha)^(1.0 / (eta + 1.0));
    else
        betaq = (1.0 / (2.0 - randu * alpha))^(1.0 / (eta + 1.0));
    end
    beta = betaq;
end
