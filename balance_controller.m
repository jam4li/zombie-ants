function bal = balance_controller(pop, fitness, stagnation, gen, opts)
%BALANCE_CONTROLLER  Adaptive Convergence ↔ Divergence tradeoff.
%
% Primary design goal of this GA:
%   keep the HIGHEST balance between
%     - Convergence (exploitation / intensification)
%     - Divergence  (exploration / diversification)
%
% Signals used:
%   1) Normalized phenotypic diversity of the colony
%   2) Fitness spread (how uneven the colony is)
%   3) Stagnation (generations without global improvement)
%
% Output bal:
%   .diversity   in [0, 1]   (0 = collapsed, 1 = highly spread)
%   .stagnation  integer
%   .explore     in [0, 1]   divergence weight
%   .exploit     in [0, 1]   convergence weight  (= 1 - explore)
%   plus adapted operator knobs (infectRate, wanderScale, ...)

    span = opts.ub - opts.lb;
    span(span < eps) = 1;

    % --- Diversity: mean per-gene std / half-range (clipped) ---
    geneStd = std(pop, 0, 1);
    divRaw = mean(geneStd ./ (0.5 * span));
    diversity = min(1, max(0, divRaw));

    % --- Fitness spread (relative IQR) ---
    fq = quantile(fitness, [0.25, 0.75]);
    fitSpread = (fq(2) - fq(1)) / (abs(median(fitness)) + eps);
    fitSpread = min(1, fitSpread);

    stagNorm = min(1, stagnation / max(1, opts.stagnationHorizon));

    % Mild early-run bias toward divergence (Schwefel is highly multimodal)
    progress = gen / max(1, opts.maxGen);
    earlyBoost = max(0, 1 - progress / opts.exploreWarmupFrac);

    % --- Core tradeoff ---
    % Low diversity OR high stagnation → need DIVERGENCE
    % High diversity AND improving → allow CONVERGENCE
    needExplore = opts.wDiversity * (1 - diversity) ...
                + opts.wStagnation * stagNorm ...
                + opts.wEarly * earlyBoost ...
                + opts.wFitSpread * (1 - fitSpread);

    explore = min(opts.exploreMax, max(opts.exploreMin, needExplore));
    exploit = 1 - explore;

    % --- Map tradeoff onto operator knobs ---
    bal = struct();
    bal.diversity = diversity;
    bal.stagnation = stagnation;
    bal.explore = explore;
    bal.exploit = exploit;

    % Divergence knobs ↑ with explore
    bal.infectRate = lerp(opts.infectRateMin, opts.infectRateMax, explore);
    bal.wanderScale = lerp(opts.wanderScaleMin, opts.wanderScaleMax, explore);
    bal.wanderNoise = lerp(opts.wanderNoiseMin, opts.wanderNoiseMax, explore);
    bal.randomRestartProb = lerp(opts.restartMin, opts.restartMax, explore);
    bal.immigrantNoise = lerp(opts.immigrantNoiseMin, opts.immigrantNoiseMax, explore);
    bal.pm = lerp(opts.pmMin, opts.pmMax, explore);

    % Convergence knobs ↑ with exploit (tighter local search / selection)
    bal.sporeRadius = lerp(opts.sporeRadiusMax, opts.sporeRadiusMin, exploit);
    bal.etaC = lerp(opts.etaCMin, opts.etaCMax, exploit);
    bal.etaM = lerp(opts.etaMMin, opts.etaMMax, exploit);
    bal.tournamentK = round(lerp(opts.tournamentKMin, opts.tournamentKMax, exploit));
    bal.nSpores = max(1, round(lerp(opts.nSporesMin, opts.nSporesMax, exploit)));

    bal.lockMin = opts.lockMin;
    bal.lockMax = opts.lockMax;
end

function y = lerp(a, b, t)
    y = a + (b - a) * t;
end
