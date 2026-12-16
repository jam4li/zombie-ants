function result = ga_zombie_ants(opts)
%GA_ZOMBIE_ANTS  Real-coded GA with a zombie-ant (Ophiocordyceps) operator.
%
%   result = GA_ZOMBIE_ANTS(opts) minimises opts.objective inside the box
%   [opts.lb, opts.ub]. Every option has a default (see FILL_DEFAULTS below);
%   GA_ZOMBIE_ANTS() solves Schwefel f(8), n = 30, on [-500, 500].
%
% PRIMARY GOAL
%   The highest balance between Convergence (exploitation) and Divergence
%   (exploration). Schwefel f(8) punishes any imbalance: its best basin
%   (x_i = 420.97) lies far from the second best (x_i = -302.52), so a GA
%   that converges early keeps wrong genes it can never repair, and a GA
%   that never converges cannot reach an accurate answer.
%
% ONE GENERATION (= one day in the colony)
%   1) BALANCE_CONTROLLER measures colony diversity, compares it with the
%      planned diversity and returns the explore / exploit weights (PI
%      feedback while the plan asks for diversity, exploreMin afterwards).
%   2) Genetic algorithm on the healthy ants:
%        tournament selection -> SBX crossover -> replacement.
%      Each child meets a few random healthy ants. It competes with the
%      worst one with probability exploit ^ crowdingPower (CONVERGENCE),
%      otherwise with the most similar one (crowding: keeps the niches,
%      DIVERGENCE). The child enters the colony only if it is better and
%      not a duplicate.
%   3) ZOMBIE_FUNGUS_OPERATOR, the new mutation + elimination operator:
%        infection -> far wandering -> local search -> death grip ->
%        spores -> elimination of unsuitable ants.
%      Infected ants have left the nest: they still pass on genes as
%      parents, but children cannot take their place until they die.
%
%   opts.useZombie = false gives the plain-GA baseline: the same loop with
%   classical polynomial mutation in place of the zombie-fungus operator.
%   opts.fixedExplore = w switches the controller off and keeps the explore
%   weight at w for the whole run (see BALANCE_ABLATION).
%
% RESULT
%   .bestX, .bestF           best solution and its objective value
%   .nFE, .nGen, .elapsed    evaluations used, generations, seconds
%   Per generation (column vectors):
%   .history                 best objective value so far
%   .feHistory               evaluations used so far
%   .diversityHistory        colony diversity in [0, 1]
%   .targetHistory           planned diversity
%   .exploreHistory          explore weight (exploit = 1 - explore)
%   .infectedHistory         number of infected ants
%   .sporeRadiusHistory      local step size (fraction of the range)
%   .explorationPct, .exploitationPct
%                            diversity-based balance of Hussain et al. (2019):
%                            100 * Div / max(Div) and its complement
%   .opts                    options actually used
%
% See also BALANCE_CONTROLLER, ZOMBIE_FUNGUS_OPERATOR, MAIN, COMPARE_GA_VARIANTS,
%   BALANCE_ABLATION.

    if nargin < 1
        opts = struct();
    end
    opts = fill_defaults(opts);

    if ~isempty(opts.seed)
        rng(opts.seed);
    end

    N = opts.popSize;
    D = opts.nDim;
    lb = opts.lb;
    ub = opts.ub;
    objective = opts.objective;

    pop = lb + rand(N, D) .* (ub - lb);
    fitness = objective(pop);
    nFE = N;
    [bestF, bestIdx] = min(fitness);
    bestX = pop(bestIdx, :);

    zstate = struct();
    zstate.infected = false(N, 1);
    zstate.day = zeros(N, 1);
    zstate.lockDay = zeros(N, 1);
    zstate.farDays = zeros(N, 1);
    zstate.startFit = fitness;
    zstate.sporeRadius = opts.sporeRadiusMax;
    integral = opts.exploreMax;         % memory of the balance controller

    % Every generation costs at least this many evaluations
    minCostPerGen = max(2, 2 * floor(N * (1 - opts.infectRate) / 2) - 2);
    maxGen = ceil((opts.maxFE - nFE) / minCostPerGen) + 1;
    history = zeros(maxGen, 1);
    feHist = zeros(maxGen, 1);
    divHist = zeros(maxGen, 1);
    targetHist = zeros(maxGen, 1);
    exploreHist = zeros(maxGen, 1);
    infectedHist = zeros(maxGen, 1);
    radiusHist = zeros(maxGen, 1);

    gen = 0;
    t0 = tic;

    while nFE < opts.maxFE
        gen = gen + 1;

        % --- 1) Convergence / Divergence balance ---
        [bal, integral] = balance_controller(pop, nFE / opts.maxFE, integral, opts);

        % --- 2) Genetic algorithm on the healthy ants ---
        healthy = find(~zstate.infected);
        nPairs = floor(numel(healthy) / 2);
        if nPairs > 0
            parents = tournament_select(fitness, 2 * nPairs, opts.tournamentK);
            [child1, child2] = sbx_crossover( ...
                pop(parents(1:nPairs), :), pop(parents(nPairs+1:end), :), ...
                opts.pc, opts.etaC, lb, ub);
            children = [child1; child2];
            if ~opts.useZombie
                children = polynomial_mutation(children, opts.pm, opts.etaM, lb, ub);
            end
            childFit = objective(children);
            nFE = nFE + 2 * nPairs;

            [pop, fitness] = replace_in_colony(pop, fitness, children, childFit, ...
                healthy, bal.pCrowding, opts.window);
        end

        % --- 3) Zombie-fungus operator (new mutation + elimination) ---
        if opts.useZombie
            [pop, fitness, zstate, used] = zombie_fungus_operator( ...
                pop, fitness, zstate, bal, opts);
            nFE = nFE + used;
        end

        % --- Bookkeeping ---
        [genBest, bestIdx] = min(fitness);
        if genBest < bestF
            bestF = genBest;
            bestX = pop(bestIdx, :);
        end
        history(gen) = bestF;
        feHist(gen) = nFE;
        divHist(gen) = bal.diversity;
        targetHist(gen) = bal.target;
        exploreHist(gen) = bal.explore;
        infectedHist(gen) = sum(zstate.infected);
        radiusHist(gen) = zstate.sporeRadius;

        if opts.verbose && (gen == 1 || mod(gen, opts.displayEvery) == 0 || nFE >= opts.maxFE)
            fprintf(['Gen %4d | FE %6d | best = %.6f | div = %.3f (plan %.3f) | ' ...
                     'explore = %.2f | exploit = %.2f | infected = %d\n'], ...
                gen, nFE, bestF, bal.diversity, bal.target, ...
                bal.explore, bal.exploit, infectedHist(gen));
        end
    end

    used = 1:gen;
    result = struct();
    result.bestX = bestX;
    result.bestF = bestF;
    result.nFE = nFE;
    result.nGen = gen;
    result.elapsed = toc(t0);
    result.history = history(used);
    result.feHistory = feHist(used);
    result.diversityHistory = divHist(used);
    result.targetHistory = targetHist(used);
    result.exploreHistory = exploreHist(used);
    result.infectedHistory = infectedHist(used);
    result.sporeRadiusHistory = radiusHist(used);
    result.explorationPct = 100 * result.diversityHistory / max(result.diversityHistory);
    result.exploitationPct = 100 - result.explorationPct;
    result.opts = opts;
end

function [pop, fitness] = replace_in_colony(pop, fitness, children, childFit, residents, pCrowding, window)
%REPLACE_IN_COLONY  Steady-state replacement with a tunable balance.
%   Each child meets `window` random residents and challenges either the most
%   similar one (probability pCrowding, preserves niches) or the worst one.
%   It takes that ant's place only if it is better and not already present.
    nResidents = numel(residents);
    window = min(window, nResidents);

    for c = 1:size(children, 1)
        child = children(c, :);
        met = residents(randi(nResidents, window, 1));
        if rand < pCrowding
            [~, j] = min(sum(abs(pop(met, :) - child), 2));
        else
            [~, j] = max(fitness(met));
        end
        rival = met(j);

        if childFit(c) < fitness(rival) && ~any(all(pop == child, 2))
            pop(rival, :) = child;
            fitness(rival) = childFit(c);
        end
    end
end

function opts = fill_defaults(opts)
    defaults = struct( ...
        ... % --- problem ---
        'objective', @schwefel, ... % f(pop): N x D -> N x 1, minimised
        'nDim', 30, ...
        'lb', -500, ...             % scalar or 1 x nDim
        'ub', 500, ...
        ... % --- budget / run ---
        'popSize', 120, ...
        'maxFE', 72000, ...         % objective evaluations (= 120 ants x 600)
        'seed', 42, ...             % [] keeps the current random stream
        'verbose', true, ...
        'displayEvery', 25, ...
        ... % --- genetic algorithm ---
        'useZombie', true, ...      % false -> plain GA with polynomial mutation
        'pc', 1.0, ...              % crossover probability
        'pm', [], ...               % plain GA only; default 1 / nDim
        'etaM', 20, ...             % plain GA only
        'window', 20, ...           % residents met by a child at replacement
        'tournamentK', 2, ...       % parent tournament size
        'etaC', 2, ...              % SBX distribution index
        ... % --- balance controller ---
        'exploreFrac', 0.45, ...    % share of the budget with planned diversity > 0
        'diversityPower', 1, ...    % shape of the plan (1 = linear decay)
        'balanceKp', 2, ...         % proportional gain on the diversity error
        'balanceKi', 0.2, ...       % integral gain (per generation)
        'crowdingPower', 3, ...     % P(replace the worst) = exploit ^ crowdingPower
        'exploreMin', 0.3, ...      % floor, and the weight once the plan is over
        'exploreMax', 1.0, ...
        'fixedExplore', [], ...     % [] = adaptive; a number switches the controller off
        ... % --- zombie-fungus operator ---
        'infectRate', 0.20, ...     % share of the colony that is infected
        'lockMin', 4, ...           % days from infection to death grip
        'lockMax', 10, ...
        'nSpores', 4, ...           % spores released at the death grip
        'immigrantRateMax', 0.1, ...
        'sporeRadiusMax', 0.05, ... % local step / range: start value and cap
        'sporeRadiusMin', 1e-14, ...
        'sporeRadiusGrowth', 1.5);  % 1/5-rule factor

    unknown = setdiff(fieldnames(opts), fieldnames(defaults));
    if ~isempty(unknown)
        error('ga_zombie_ants:unknownOption', 'Unknown option "%s".', unknown{1});
    end

    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(opts, names{i})
            opts.(names{i}) = defaults.(names{i});
        end
    end

    if isscalar(opts.lb)
        opts.lb = opts.lb * ones(1, opts.nDim);
    end
    if isscalar(opts.ub)
        opts.ub = opts.ub * ones(1, opts.nDim);
    end
    opts.lb = reshape(opts.lb, 1, []);
    opts.ub = reshape(opts.ub, 1, []);
    if isempty(opts.pm)
        opts.pm = 1 / opts.nDim;
    end

    check(isa(opts.objective, 'function_handle'), 'objective must be a function handle.');
    check(numel(opts.lb) == opts.nDim && numel(opts.ub) == opts.nDim, ...
        'lb and ub must be scalars or have nDim elements.');
    check(all(opts.ub > opts.lb), 'Every ub must be greater than its lb.');
    check(opts.popSize >= 4, 'popSize must be at least 4.');
    check(opts.maxFE > opts.popSize, 'maxFE must exceed popSize.');
    check(opts.infectRate >= 0 && opts.infectRate < 1, 'infectRate must be in [0, 1).');
    check(opts.lockMin >= 1 && opts.lockMax >= opts.lockMin, ...
        'Need 1 <= lockMin <= lockMax.');
    check(opts.exploreMin >= 0 && opts.exploreMax <= 1 && opts.exploreMin <= opts.exploreMax, ...
        'Need 0 <= exploreMin <= exploreMax <= 1.');
    check(opts.exploreFrac > 0 && opts.exploreFrac <= 1, 'exploreFrac must be in (0, 1].');
    check(opts.tournamentK >= 1 && opts.nSpores >= 1 && opts.window >= 1, ...
        'tournamentK, nSpores and window must be at least 1.');
    check(opts.diversityPower > 0 && opts.crowdingPower > 0, ...
        'diversityPower and crowdingPower must be positive.');
    check(opts.balanceKp >= 0 && opts.balanceKi >= 0, ...
        'balanceKp and balanceKi must not be negative.');
    check(isempty(opts.fixedExplore) || (opts.fixedExplore >= 0 && opts.fixedExplore <= 1), ...
        'fixedExplore must be empty or in [0, 1].');
end

function check(condition, message)
    if ~condition
        error('ga_zombie_ants:invalidOption', '%s', message);
    end
end
