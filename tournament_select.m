function winners = tournament_select(fitness, nSelect, k, pool)
%TOURNAMENT_SELECT  k-tournament selection for minimisation (vectorised).
%
%   winners = TOURNAMENT_SELECT(fitness, nSelect, k) runs nSelect independent
%   tournaments of size k and returns the INDICES of the winners (lowest
%   fitness wins). k = 1 is uniform random selection; larger k means higher
%   selection pressure.
%
%   winners = TOURNAMENT_SELECT(fitness, nSelect, k, pool) restricts the
%   entrants to the indices listed in pool.

    if nargin < 4 || isempty(pool)
        pool = (1:numel(fitness)).';
    end
    pool = pool(:);

    entrants = reshape(pool(randi(numel(pool), nSelect, k)), nSelect, k);
    [~, best] = min(reshape(fitness(entrants), nSelect, k), [], 2);
    winners = entrants(sub2ind([nSelect, k], (1:nSelect).', best));
end
