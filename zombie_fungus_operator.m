function [pop, fitness, state, nEvals] = zombie_fungus_operator(pop, fitness, state, bal, opts)
%ZOMBIE_FUNGUS_OPERATOR  Ophiocordyceps unilateralis mutation + elimination.
%
%   [pop, fitness, state, nEvals] = ZOMBIE_FUNGUS_OPERATOR(pop, fitness, state, bal, opts)
%   advances every infected ant by one day (one GA generation = one day) and
%   returns the number of objective evaluations it used.
%
% Biology -> operator
%   1) INFECTION      Spores infect foraging ants. A fixed share of the colony
%                     (opts.infectRate) is always infected; the hosts are
%                     healthy ants drawn at random.
%   2) NEST LEAVING   DIVERGENCE. For the first part of its 4-10 day life the
%                     zombie walks to a random place along one coordinate.
%   3) MICRO-CLIMATE  CONVERGENCE. For the rest of its life it takes small
%      SEARCH         steps around where it is. The fungus only lets the ant
%                     settle where conditions are better, so every move is
%                     kept only if it improves the objective.
%   4) DEATH GRIP     On day lockDay (drawn from 4..10) the ant bites the leaf
%                     vein and stays there.
%   5) SPORE RELEASE  CONVERGENCE. The fungus releases spores close to the
%                     cadaver; the best spore becomes the next host there.
%   6) ELIMINATION    An ant that found no better place during its whole
%                     episode is unsuitable: it is removed and replaced by a
%                     newborn bred from two nest-mates (plus a few random
%                     genes while exploring). The colony's best ant is never
%                     eliminated.
%
% bal (from BALANCE_CONTROLLER) sets the tradeoff: bal.farFraction splits each
% life into far wandering and local search, and bal.immigrantRate sets the
% share of random genes in a newborn.
%
% state fields (one row per ant unless noted)
%   .infected  logical      .day       days since infection
%   .lockDay   day of the death grip   .farDays   days of far wandering
%   .startFit  fitness when infected
%   .sporeRadius (scalar)   local step size as a fraction of the range,
%                           adapted by the 1/5 success rule

    [N, D] = size(pop);
    lb = opts.lb;
    span = opts.ub - opts.lb;
    nEvals = 0;

    % --- 1) Infection ---
    healthy = find(~state.infected);
    nNew = min(round(opts.infectRate * N) - sum(state.infected), numel(healthy));
    hosts = healthy(randperm(numel(healthy), max(nNew, 0)));
    for t = 1:numel(hosts)
        i = hosts(t);
        lifeSpan = randi([opts.lockMin, opts.lockMax]);
        state.infected(i) = true;
        state.day(i) = 0;
        state.lockDay(i) = lifeSpan;
        state.farDays(i) = min(lifeSpan, max(1, ceil(bal.farFraction * lifeSpan)));
        state.startFit(i) = fitness(i);
    end

    % --- 2) + 3) One day of wandering for every zombie ---
    zombies = find(state.infected);
    nZ = numel(zombies);
    if nZ > 0
        gene = randi(D, nZ, 1);
        at = sub2ind([nZ, D], (1:nZ).', gene);
        geneLb = reshape(lb(gene), nZ, 1);
        geneSpan = reshape(span(gene), nZ, 1);
        isFar = state.day(zombies) < state.farDays(zombies);

        candidate = pop(zombies, :);
        farPlace = geneLb + rand(nZ, 1) .* geneSpan;
        nearPlace = candidate(at) + state.sporeRadius * geneSpan .* randn(nZ, 1);
        newValue = nearPlace;
        newValue(isFar) = farPlace(isFar);
        candidate(at) = reflect_into_bounds(newValue, geneLb, geneSpan);

        candidateFit = opts.objective(candidate);
        nEvals = nEvals + nZ;

        better = candidateFit < fitness(zombies);
        pop(zombies(better), :) = candidate(better, :);
        fitness(zombies(better)) = candidateFit(better);
        state.day(zombies) = state.day(zombies) + 1;
        state.sporeRadius = adapt_radius(state.sporeRadius, ...
            sum(better & ~isFar), sum(~isFar), opts);
    end

    % --- 4) Death grip ---
    dying = find(state.infected & state.day >= state.lockDay);
    for t = 1:numel(dying)
        i = dying(t);

        % --- 5) Spore release around the cadaver ---
        nSpores = opts.nSpores;
        gene = randi(D, nSpores, 1);
        at = sub2ind([nSpores, D], (1:nSpores).', gene);
        geneLb = reshape(lb(gene), nSpores, 1);
        geneSpan = reshape(span(gene), nSpores, 1);

        spores = repmat(pop(i, :), nSpores, 1);
        landing = spores(at) + state.sporeRadius * geneSpan .* randn(nSpores, 1);
        spores(at) = reflect_into_bounds(landing, geneLb, geneSpan);

        sporeFit = opts.objective(spores);
        nEvals = nEvals + nSpores;
        state.sporeRadius = adapt_radius(state.sporeRadius, ...
            sum(sporeFit < fitness(i)), nSpores, opts);

        [bestSporeFit, bestSpore] = min(sporeFit);
        if bestSporeFit < fitness(i)
            pop(i, :) = spores(bestSpore, :);
            fitness(i) = bestSporeFit;
        end

        % --- 6) Elimination of an unsuitable ant ---
        [~, colonyBest] = min(fitness);
        suitable = (fitness(i) < state.startFit(i)) || (i == colonyBest);
        if ~suitable
            others = [1:i-1, i+1:N];
            parents = tournament_select(fitness, 2, opts.tournamentK, others);
            newborn = pop(parents(1), :);
            fromSecond = rand(1, D) < 0.5;
            newborn(fromSecond) = pop(parents(2), fromSecond);

            isRandom = rand(1, D) < bal.immigrantRate;
            randomGenes = lb + rand(1, D) .* span;
            newborn(isRandom) = randomGenes(isRandom);

            pop(i, :) = newborn;
            fitness(i) = opts.objective(newborn);
            nEvals = nEvals + 1;
        end

        state.infected(i) = false;
        state.day(i) = 0;
    end
end

function radius = adapt_radius(radius, nSuccess, nTrials, opts)
%ADAPT_RADIUS  1/5 success rule: grow after a success, shrink after a failure.
%   The radius is stationary when one local step in five improves the ant.
    if nTrials == 0
        return;
    end
    radius = radius * opts.sporeRadiusGrowth ^ (nSuccess - (nTrials - nSuccess) / 4);
    radius = min(opts.sporeRadiusMax, max(opts.sporeRadiusMin, radius));
end

function x = reflect_into_bounds(x, lb, span)
%REFLECT_INTO_BOUNDS  Mirror out-of-range values back into [lb, lb + span].
    y = mod(x - lb, 2 * span);
    beyond = y > span;
    y(beyond) = 2 * span(beyond) - y(beyond);
    x = lb + y;
end
