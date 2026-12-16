function [child1, child2] = sbx_crossover(parent1, parent2, pc, etaC, lb, ub)
%SBX_CROSSOVER  Bounded Simulated Binary Crossover (Deb & Agrawal), vectorised.
%
%   [child1, child2] = SBX_CROSSOVER(parent1, parent2, pc, etaC, lb, ub)
%   recombines row i of parent1 with row i of parent2.
%
%   pc    : probability that a pair is recombined at all
%   etaC  : distribution index. Small etaC -> children far from the parents
%           (divergence); large etaC -> children close to them (convergence)
%   lb,ub : 1 x D bounds
%
%   As in Deb's reference implementation each gene of a recombined pair is
%   crossed with probability 0.5, and the children spread in proportion to
%   the distance between the parents, so the operator refines automatically
%   as the colony converges.

    [nPairs, D] = size(parent1);
    child1 = parent1;
    child2 = parent2;

    crossed = (rand(nPairs, 1) < pc) & (rand(nPairs, D) < 0.5) ...
            & (abs(parent1 - parent2) > 1e-14);
    if ~any(crossed(:))
        return;
    end

    low = min(parent1, parent2);
    high = max(parent1, parent2);
    gap = high - low;
    gap(~crossed) = 1;                       % dummy value, never used
    u = rand(nPairs, D);

    betaLow = spread_factor(u, 1 + 2 * (low - lb) ./ gap, etaC);
    betaHigh = spread_factor(u, 1 + 2 * (ub - high) ./ gap, etaC);
    lowChild = 0.5 * ((low + high) - betaLow .* gap);
    highChild = 0.5 * ((low + high) + betaHigh .* gap);

    % Hand the two children to the two offspring at random
    swap = rand(nPairs, D) < 0.5;
    first = lowChild;
    first(swap) = highChild(swap);
    second = highChild;
    second(swap) = lowChild(swap);

    child1(crossed) = first(crossed);
    child2(crossed) = second(crossed);
    child1 = min(max(child1, lb), ub);
    child2 = min(max(child2, lb), ub);
end

function betaQ = spread_factor(u, beta, etaC)
    alpha = 2 - beta .^ (-(etaC + 1));
    contracting = u <= 1 ./ alpha;
    betaQ = (1 ./ (2 - u .* alpha)) .^ (1 / (etaC + 1));
    betaQ(contracting) = (u(contracting) .* alpha(contracting)) .^ (1 / (etaC + 1));
end
