function [bal, integral] = balance_controller(pop, progress, integral, opts)
%BALANCE_CONTROLLER  Closed-loop Convergence <-> Divergence tradeoff.
%
%   [bal, integral] = BALANCE_CONTROLLER(pop, progress, integral, opts)
%
%   pop      : N x D colony (healthy and infected ants)
%   progress : used budget in [0, 1]  (function evaluations / maxFE)
%   integral : controller memory from the previous generation
%              (start with opts.exploreMax)
%   opts     : options struct of GA_ZOMBIE_ANTS
%
% Primary design goal of the algorithm: the highest balance between
%   Divergence  (exploration)  - keep the colony spread over many basins
%   Convergence (exploitation) - refine the best basin to high accuracy
%
% How the balance is produced
%   1) MEASURE   colony diversity = mean absolute deviation from the per-gene
%                median, scaled so that a uniformly random colony gives 1 and
%                a collapsed colony gives 0.
%   2) PLAN      a target diversity that falls from 1 to 0 during the first
%                opts.exploreFrac of the budget (divergence phase) and stays
%                0 afterwards (convergence phase).
%   3) CORRECT   Divergence phase: PI feedback on the error
%                e = target - diversity:
%                    integral = integral + Ki * e
%                    explore  = integral + Kp * e
%                Colony converging too early  -> explore goes up.
%                Colony still too scattered   -> explore goes down.
%                The integral term removes the steady error a purely
%                proportional rule leaves, so the diversity follows the plan.
%                Convergence phase: explore = exploreMin, so the remaining
%                budget goes to refining the answer.
%   4) ACT       explore (and exploit = 1 - explore) set the operator knobs.
%
%   explore and the integral are clamped to [exploreMin, exploreMax] (the
%   clamp on the integral is the anti-windup). exploreMin > 0 means the
%   search never becomes purely greedy: a few far moves remain to repair a
%   gene left in a wrong basin. A non-empty opts.fixedExplore switches the
%   feedback off and uses that constant weight (ablation).
%
% Output bal
%   .diversity, .target, .explore, .exploit            all in [0, 1]
%   .pCrowding      P(child competes with its most similar ant, not the worst)
%   .farFraction    share of a zombie's life spent wandering far from the nest
%   .immigrantRate  share of random genes in an ant replacing an eliminated one

    span = opts.ub - opts.lb;

    % --- 1) Measure ---
    geneSpread = mean(abs(pop - median(pop, 1)), 1);
    diversity = min(1, mean(geneSpread ./ (span / 4)));

    % --- 2) Plan ---
    target = max(0, 1 - progress / opts.exploreFrac) ^ opts.diversityPower;

    % --- 3) Correct ---
    if ~isempty(opts.fixedExplore)
        explore = opts.fixedExplore;     % controller off (ablation)
    elseif target > 0
        err = target - diversity;
        integral = clamp(integral + opts.balanceKi * err, opts.exploreMin, opts.exploreMax);
        explore = clamp(integral + opts.balanceKp * err, opts.exploreMin, opts.exploreMax);
    else
        integral = opts.exploreMin;      % plan is over: convergence phase
        explore = opts.exploreMin;
    end
    exploit = 1 - explore;

    % --- 4) Act ---
    bal = struct();
    bal.diversity = diversity;
    bal.target = target;
    bal.explore = explore;
    bal.exploit = exploit;

    % Replacement rule. Diversity reacts to the share of replace-the-worst
    % duels on a logarithmic scale (1 % of them already collapses the
    % colony), so that share is exploit ^ crowdingPower: the whole explore
    % range then has a graded effect instead of only its top few percent.
    bal.pCrowding = 1 - exploit ^ opts.crowdingPower;

    % Zombie-fungus operator
    bal.farFraction = explore;
    bal.immigrantRate = opts.immigrantRateMax * explore;
end

function y = clamp(x, lo, hi)
    y = min(hi, max(lo, x));
end
