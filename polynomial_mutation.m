function pop = polynomial_mutation(pop, pm, etaM, lb, ub)
%POLYNOMIAL_MUTATION  Bounded polynomial mutation (Deb), vectorised.
%
%   pm    : per-gene mutation probability (typically 1/D)
%   etaM  : distribution index (typically 20)
%   lb,ub : 1 x D bounds
%
%   This is the classical GA mutation. It is used only by the plain-GA
%   baseline (opts.useZombie = false); in the Zombie-Ant GA the
%   zombie-fungus operator takes the place of the mutation operator.

    [n, D] = size(pop);
    span = ub - lb;
    mutate = (rand(n, D) < pm) & (span > 0);
    if ~any(mutate(:))
        return;
    end
    span(span <= 0) = 1;

    u = rand(n, D);
    toLower = (pop - lb) ./ span;
    toUpper = (ub - pop) ./ span;
    power = 1 / (etaM + 1);

    delta = 1 - (2 * (1 - u) + 2 * (u - 0.5) .* (1 - toUpper) .^ (etaM + 1)) .^ power;
    down = u <= 0.5;
    deltaDown = (2 * u + (1 - 2 * u) .* (1 - toLower) .^ (etaM + 1)) .^ power - 1;
    delta(down) = deltaDown(down);

    mutated = pop + delta .* span;
    pop(mutate) = mutated(mutate);
    pop = min(max(pop, lb), ub);
end
