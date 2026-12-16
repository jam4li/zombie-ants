function result = ga_zombie_ants(opts)
%GA_ZOMBIE_ANTS  Real-coded GA with balanced Convergence ↔ Divergence.
%
% PRIMARY GOAL
%   Highest tradeoff/balance between:
%     Convergence (exploitation)  and  Divergence (exploration)
%
% Mechanism
%   Each generation, balance_controller measures diversity + stagnation
%   and adapts GA / zombie-fungus knobs before breeding and infection.
%
% Objective (default): Schwefel f(8)
%   f(x) = sum_i -x_i * sin(sqrt(|x_i|)),  x in [-500,500]^n, n=30

    if nargin < 1
        opts = struct();
    end
    opts = fill_defaults(opts);

    rng(opts.seed);

    N = opts.popSize;
    D = opts.nDim;
    lb = opts.lb;
    ub = opts.ub;

    pop = lb + rand(N, D) .* (ub - lb);
    fitness = schwefel(pop);

    [bestF, bIdx] = min(fitness);
    bestX = pop(bIdx, :);
    history = zeros(opts.maxGen, 1);
    divHist = zeros(opts.maxGen, 1);
    exploreHist = zeros(opts.maxGen, 1);
    stagnation = 0;

    zstate = struct();
    zstate.infected = false(N, 1);
    zstate.age = zeros(N, 1);
    zstate.bestPos = pop;
    zstate.bestFit = fitness;
    zstate.lockDay = randi([opts.lockMin, opts.lockMax], N, 1);
    zstate.lastColonyBest = bestF;

    zBase = struct('lb', lb, 'ub', ub, ...
        'lockMin', opts.lockMin, 'lockMax', opts.lockMax);

    t0 = tic;

    for gen = 1:opts.maxGen
        % --- Adaptive Convergence / Divergence balance ---
        bal = balance_controller(pop, fitness, stagnation, gen, opts);
        divHist(gen) = bal.diversity;
        exploreHist(gen) = bal.explore;

        % --- Steady-state breeding with balanced selection/mutation ---
        for b = 1:opts.breedPerGen
            parents = tournament_select(pop, fitness, 2, bal.tournamentK);
            children = sbx_crossover(parents, opts.pc, bal.etaC, lb, ub);
            children = polynomial_mutation(children, bal.pm, bal.etaM, lb, ub);
            childFit = schwefel(children);

            for c = 1:size(children, 1)
                [~, worstIdx] = max(fitness);
                % Soft acceptance: always if better; else with explore probability
                accept = (childFit(c) <= fitness(worstIdx)) || (rand < 0.15 * bal.explore);
                if accept
                    pop(worstIdx, :) = children(c, :);
                    fitness(worstIdx) = childFit(c);
                    zstate.infected(worstIdx) = false;
                    zstate.age(worstIdx) = 0;
                    zstate.bestPos(worstIdx, :) = pop(worstIdx, :);
                    zstate.bestFit(worstIdx) = fitness(worstIdx);
                    zstate.lockDay(worstIdx) = randi([opts.lockMin, opts.lockMax]);
                end
            end
        end

        % --- Zombie fungus operator (novel mutation + elimination) ---
        [pop, fitness, zstate] = zombie_fungus_operator(pop, fitness, zstate, zBase, bal);

        [genBest, bIdx] = min(fitness);
        if genBest < bestF - 1e-12
            bestF = genBest;
            bestX = pop(bIdx, :);
            stagnation = 0;
        else
            stagnation = stagnation + 1;
        end
        history(gen) = bestF;

        if opts.verbose && (gen == 1 || mod(gen, opts.displayEvery) == 0 || gen == opts.maxGen)
            fprintf(['Gen %4d | best = %.6f | div = %.3f | ' ...
                     'explore = %.2f | exploit = %.2f | infected = %d\n'], ...
                gen, bestF, bal.diversity, bal.explore, bal.exploit, sum(zstate.infected));
        end
    end

    result = struct();
    result.bestX = bestX;
    result.bestF = bestF;
    result.history = history;
    result.diversityHistory = divHist;
    result.exploreHistory = exploreHist;
    result.elapsed = toc(t0);
    result.opts = opts;
    result.knownOptApprox = -418.9829 * D;
end

function opts = fill_defaults(opts)
    defaults = struct( ...
        'nDim', 30, ...
        'lb', -500, ...
        'ub', 500, ...
        'popSize', 120, ...
        'maxGen', 600, ...
        'breedPerGen', 30, ...
        'pc', 0.9, ...
        'lockMin', 4, ...
        'lockMax', 10, ...
        'seed', 42, ...
        'verbose', true, ...
        'displayEvery', 25, ...
        'plotResult', true, ...
        ... % --- balance controller weights / schedule ---
        'wDiversity', 0.45, ...
        'wStagnation', 0.35, ...
        'wEarly', 0.15, ...
        'wFitSpread', 0.05, ...
        'exploreMin', 0.20, ...
        'exploreMax', 0.80, ...
        'stagnationHorizon', 40, ...
        'exploreWarmupFrac', 0.30, ...
        ... % --- knob ranges mapped by explore/exploit ---
        'infectRateMin', 0.08, ...
        'infectRateMax', 0.28, ...
        'wanderScaleMin', 0.12, ...
        'wanderScaleMax', 0.55, ...
        'wanderNoiseMin', 0.02, ...
        'wanderNoiseMax', 0.12, ...
        'restartMin', 0.05, ...
        'restartMax', 0.35, ...
        'immigrantNoiseMin', 0.03, ...
        'immigrantNoiseMax', 0.15, ...
        'pmMin', [], ...          % filled below as 0.5/D .. 2/D
        'pmMax', [], ...
        'sporeRadiusMin', 0.008, ...
        'sporeRadiusMax', 0.05, ...
        'etaCMin', 5, ...
        'etaCMax', 20, ...
        'etaMMin', 5, ...
        'etaMMax', 25, ...
        'tournamentKMin', 2, ...
        'tournamentKMax', 5, ...
        'nSporesMin', 2, ...
        'nSporesMax', 4);

    fn = fieldnames(defaults);
    for i = 1:numel(fn)
        if ~isfield(opts, fn{i}) || isempty(opts.(fn{i}))
            opts.(fn{i}) = defaults.(fn{i});
        end
    end

    if isscalar(opts.lb)
        opts.lb = opts.lb * ones(1, opts.nDim);
    end
    if isscalar(opts.ub)
        opts.ub = opts.ub * ones(1, opts.nDim);
    end
    if isempty(opts.pmMin)
        opts.pmMin = 0.5 / opts.nDim;
    end
    if isempty(opts.pmMax)
        opts.pmMax = 2.0 / opts.nDim;
    end
end
