function [pop, fitness, state] = zombie_fungus_operator(pop, fitness, state, opts, bal)
%ZOMBIE_FUNGUS_OPERATOR  Ophiocordyceps operator with Convergence/Divergence balance.
%
% Biological mapping:
%   1) Infection      – ants become zombie candidates
%   2) Nest leaving   – DIVERGENCE: climate search / large moves
%   3) Jaw lock       – after 4--10 generations, finalize episode
%   4) Spore release  – CONVERGENCE: intensify around a good leaf site
%                       OR DIVERGENCE: eliminate host and inject diversity
%
% bal.explore / bal.exploit (from balance_controller) steer the tradeoff:
%   high explore → more infection, larger wander, more random restarts
%   high exploit → tighter spores, stronger local intensification

    N = size(pop, 1);
    D = size(pop, 2);
    lb = opts.lb;
    ub = opts.ub;
    span = ub - lb;

    infectRate = bal.infectRate;
    wanderScale = bal.wanderScale;
    wanderNoise = bal.wanderNoise;
    sporeRadius = bal.sporeRadius;
    nSpores = bal.nSpores;
    restartProb = bal.randomRestartProb;
    immigrantNoise = bal.immigrantNoise;
    explore = bal.explore;
    exploit = bal.exploit;

    % --- 1) Infection (prefer weak ants; add random hosts when exploring) ---
    freeIdx = find(~state.infected);
    nFree = numel(freeIdx);
    targetInfected = max(0, round(infectRate * N));
    nNew = min(nFree, targetInfected - sum(state.infected));

    if nNew > 0
        freeFit = fitness(freeIdx);
        % Mixture: fitness-biased (exploit weak) + uniform (diverge / random host)
        wFit = freeFit - min(freeFit) + eps;
        wFit = wFit / sum(wFit);
        wUni = ones(nFree, 1) / nFree;
        w = exploit * wFit + explore * wUni;
        w = w / sum(w);
        pick = weighted_sample_without_replacement(freeIdx, w, nNew);

        state.infected(pick) = true;
        state.age(pick) = 0;
        state.bestPos(pick, :) = pop(pick, :);
        state.bestFit(pick) = fitness(pick);
    end

    infectedIdx = find(state.infected);
    if isempty(infectedIdx)
        return;
    end

    % --- 2) Climate search (DIVERGENCE) with mild memory pull (CONVERGENCE) ---
    % explore↑ → random climate; exploit↑ → pull toward personal best site
    memW = 0.25 + 0.50 * exploit;   % memory / intensification weight
    cliW = 1 - memW;                % climate jump weight

    for k = 1:numel(infectedIdx)
        i = infectedIdx(k);

        climate = lb + rand(1, D) .* span;
        direction = state.bestPos(i, :) - pop(i, :);
        step = wanderScale * (memW * direction + cliW * (climate - pop(i, :)));
        step = step + wanderNoise * span .* randn(1, D);

        candidate = min(max(pop(i, :) + step, lb), ub);
        fCand = schwefel(candidate);

        % Accept always while exploring; greedy while exploiting
        if (explore >= 0.5) || (fCand <= fitness(i)) || (rand < explore)
            pop(i, :) = candidate;
            fitness(i) = fCand;
        end
        state.age(i) = state.age(i) + 1;

        if fitness(i) < state.bestFit(i)
            state.bestFit(i) = fitness(i);
            state.bestPos(i, :) = pop(i, :);
        end
    end

    % --- 3) Jaw-lock / death ---
    ready = find(state.infected & (state.age >= state.lockDay));
    if isempty(ready)
        return;
    end

    medianFit = median(fitness);
    state.lastColonyBest = min(fitness);

    for t = 1:numel(ready)
        i = ready(t);
        if ~state.infected(i)
            continue;
        end

        site = state.bestPos(i, :);
        siteFit = state.bestFit(i);

        % Success threshold softens with exploration (more spore events when diverse)
        successCut = quantile(fitness, 0.5 + 0.25 * exploit);

        if siteFit <= successCut
            % CONVERGENCE: spore burst near locked leaf (local intensification)
            sporePop = zeros(nSpores, D);
            for s = 1:nSpores
                % Mix local spores with a few wider ones when explore is high
                radius = sporeRadius * (1 + explore * rand);
                spore = site + radius * span .* randn(1, D);
                sporePop(s, :) = min(max(spore, lb), ub);
            end
            sporeFit = schwefel(sporePop);

            [~, worst] = sort(fitness, 'descend');
            replaceIdx = unique([i; worst(1:min(nSpores - 1, N))], 'stable');
            replaceIdx = replaceIdx(1:min(nSpores, numel(replaceIdx)));

            for r = 1:numel(replaceIdx)
                ri = replaceIdx(r);
                % Only replace if spore is not worse than the victim (protect progress)
                if sporeFit(r) <= fitness(ri) || ri == i
                    pop(ri, :) = sporePop(r, :);
                    fitness(ri) = sporeFit(r);
                end
                state = clear_infection(state, ri, opts);
            end
        else
            % DIVERGENCE: eliminate unsuitable ant; reinject diversity
            [~, eliteIdx] = min(fitness);
            elite = pop(eliteIdx, :);

            if rand < restartProb
                immigrant = lb + rand(1, D) .* span;          % full divergence
            else
                % Blend elite pull (convergence) with noise (divergence)
                immigrant = exploit * elite ...
                          + explore * (lb + rand(1, D) .* span) ...
                          + immigrantNoise * span .* randn(1, D);
            end
            immigrant = min(max(immigrant, lb), ub);

            pop(i, :) = immigrant;
            fitness(i) = schwefel(immigrant);
            state = clear_infection(state, i, opts);
        end
    end
end

function state = clear_infection(state, i, opts)
    state.infected(i) = false;
    state.age(i) = 0;
    state.bestFit(i) = inf;
    state.bestPos(i, :) = 0;
    state.lockDay(i) = randi([opts.lockMin, opts.lockMax]);
end

function idx = weighted_sample_without_replacement(candidates, weights, k)
    idx = zeros(k, 1);
    cand = candidates(:);
    w = weights(:);

    for t = 1:k
        w = w / sum(w);
        cdf = cumsum(w);
        r = rand;
        j = find(cdf >= r, 1, 'first');
        if isempty(j)
            j = numel(cand);
        end
        idx(t) = cand(j);
        cand(j) = [];
        w(j) = [];
    end
end
