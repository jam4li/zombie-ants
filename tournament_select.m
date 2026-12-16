function parents = tournament_select(pop, fitness, nParents, k)
%TOURNAMENT_SELECT  k-tournament selection (minimization).
%   Lower fitness is better.

    n = size(pop, 1);
    parents = zeros(nParents, size(pop, 2));

    for i = 1:nParents
        idx = randi(n, k, 1);
        [~, bestLocal] = min(fitness(idx));
        parents(i, :) = pop(idx(bestLocal), :);
    end
end
