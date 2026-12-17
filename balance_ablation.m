%% Ablation of the balance controller on Schwefel f(8)
%  Question: does the closed-loop controller give a better balance between
%  Convergence and Divergence than a constant explore weight?
%
%  Every setting runs on the same seeds and is scored on both sides at once:
%    Divergence  : mean colony diversity over the run          (higher = better)
%    Convergence : worst final error f_best - f* of all runs   (lower  = better)
%  A setting solves f(8) when every run ends with an error below solvedTol.
%  The best balance is the solved setting that kept the most diversity.
%
%    Controller OFF : opts.fixedExplore = w  (constant weight, no feedback)
%    Controller ON  : opts.exploreFrac  = s  (the diversity plan lasts for the
%                     share s of the budget; the first ON row is the default)

clear; clc; close all;

nRuns = 20;                                     % seeds 1..nRuns for every setting
solvedTol = 1e-8;
fixedWeights = [0.3, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
otherPlans = [0.35, 0.40, 0.50, 0.55, 0.60];    % besides the default plan

base = struct();
base.objective = @schwefel;
base.nDim = 30;
base.lb = -500;
base.ub = 500;
base.popSize = 120;
base.maxFE = 72000;
base.verbose = false;

%% Settings
nFixed = numel(fixedWeights);
nSettings = nFixed + 1 + numel(otherPlans);
isFixed = [true(1, nFixed), false(1, nSettings - nFixed)];
settings = repmat({base}, 1, nSettings);
for c = 1:nFixed
    settings{c}.fixedExplore = fixedWeights(c);
end
for k = 1:numel(otherPlans)
    settings{nFixed + 1 + k}.exploreFrac = otherPlans(k);
end
defaultSetting = nFixed + 1;

%% Runs
[~, fStar] = schwefel(zeros(1, base.nDim));
grid01 = linspace(0, 1, 201).';                 % progress = evaluations / maxFE
err = zeros(nRuns, nSettings);
meanDiv = zeros(nRuns, nSettings);
trackErr = nan(nRuns, nSettings);
inRange = nan(nRuns, nSettings);
divCurve = zeros(numel(grid01), nSettings);
planCurve = zeros(numel(grid01), 1);
names = cell(1, nSettings);
knob = zeros(1, nSettings);                     % fixed weight or plan length

for c = 1:nSettings
    for r = 1:nRuns
        opts = settings{c};
        opts.seed = r;
        res = ga_zombie_ants(opts);
        if r == 1
            if isFixed(c)
                knob(c) = res.opts.fixedExplore;
                names{c} = sprintf('OFF  explore = %.2f', knob(c));
            else
                knob(c) = res.opts.exploreFrac;
                names{c} = sprintf('ON   plan    = %.2f', knob(c));
            end
            fprintf('%-20s', names{c});
        end

        progress = res.feHistory / res.opts.maxFE;
        diversity = res.diversityHistory;
        err(r, c) = res.bestF - fStar;
        meanDiv(r, c) = mean(diversity);
        divCurve(:, c) = divCurve(:, c) + ...
            interp1([0; progress], [diversity(1); diversity], grid01, 'linear', diversity(end)) / nRuns;

        if ~isFixed(c)
            inPlan = res.targetHistory > 0;     % divergence phase
            explore = res.exploreHistory(inPlan);
            trackErr(r, c) = mean(abs(diversity(inPlan) - res.targetHistory(inPlan)));
            inRange(r, c) = mean(explore > res.opts.exploreMin & explore < res.opts.exploreMax);
            if c == defaultSetting && r == 1
                planCurve = max(0, 1 - grid01 / res.opts.exploreFrac) .^ res.opts.diversityPower;
            end
        end
        fprintf('.');
    end
    fprintf('\n');
end
names{defaultSetting} = [names{defaultSetting}, ' *'];

%% Table
worstErr = max(err, [], 1);
diversityScore = mean(meanDiv, 1);
solved = worstErr < solvedTol;
idxOff = find(isFixed);                         % in the order of fixedWeights
idxOn = find(~isFixed);
[~, order] = sort(knob(idxOn));
idxOn = idxOn(order);                           % in the order of plan length

fprintf('\nSchwefel f(8), n = %d: %d runs per setting, %d evaluations per run\n', ...
    base.nDim, nRuns, base.maxFE);
fprintf('Controller OFF = constant explore weight, ON = PI feedback (* = default)\n\n');
fprintf('%-22s %12s %12s %8s %10s %10s %9s\n', 'Setting', 'Median err', 'Worst err', ...
    'Solved', 'Diversity', 'Track err', 'In range');
for c = [idxOff, idxOn]
    fprintf('%-22s %12.1e %12.1e %7.0f%% %10.3f', names{c}, median(err(:, c)), ...
        worstErr(c), 100 * mean(err(:, c) < solvedTol), diversityScore(c));
    if isFixed(c)
        fprintf(' %10s %9s\n', '-', '-');
    else
        fprintf(' %10.3f %8.0f%%\n', mean(trackErr(:, c)), 100 * mean(inRange(:, c)));
    end
end
fprintf(['\nSolved    : runs with f_best - f* < %.0e\n', ...
         'Diversity : mean colony diversity over the run (1 = random colony)\n', ...
         'Track err : mean |measured - planned diversity| while the plan is > 0\n', ...
         'In range  : share of that phase with the explore weight inside its limits\n'], solvedTol);

%% Verdict: most diversity among the settings that solve every run
bestOff = 0;                                    % 0 = no such setting
bestOn = 0;
candidates = find(solved & isFixed);
if ~isempty(candidates)
    [~, k] = max(diversityScore(candidates));
    bestOff = candidates(k);
end
candidates = find(solved & ~isFixed);
if ~isempty(candidates)
    [~, k] = max(diversityScore(candidates));
    bestOn = candidates(k);
end
fprintf('\nBest balance with every run solved (error < %.0e):\n', solvedTol);
if bestOff > 0
    fprintf('  Controller OFF : explore = %.2f  -> diversity %.3f, worst error %.1e\n', ...
        knob(bestOff), diversityScore(bestOff), worstErr(bestOff));
else
    fprintf('  Controller OFF : no constant weight solves every run\n');
end
if bestOn > 0
    fprintf('  Controller ON  : plan    = %.2f  -> diversity %.3f, worst error %.1e\n', ...
        knob(bestOn), diversityScore(bestOn), worstErr(bestOn));
else
    fprintf('  Controller ON  : no plan solves every run\n');
end
fprintf('  Default        : plan    = %.2f  -> diversity %.3f, worst error %.1e\n', ...
    knob(defaultSetting), diversityScore(defaultSetting), worstErr(defaultSetting));
if bestOff > 0 && bestOn > 0
    fprintf('  Diversity gained over the best constant weight: %+.0f%% (best plan)', ...
        100 * (diversityScore(bestOn) / diversityScore(bestOff) - 1));
    if solved(defaultSetting)
        fprintf(', %+.0f%% (default)', ...
            100 * (diversityScore(defaultSetting) / diversityScore(bestOff) - 1));
    end
    fprintf('\n');
end

%% Plots
offColor = [0.85, 0.33, 0.10];
onColor = [0.00, 0.45, 0.74];
figure('Name', 'Balance controller ablation', 'Color', 'w', 'Position', [100, 100, 1200, 480]);

% Tradeoff: the further right and the lower, the better
subplot(1, 2, 1);
hOff = semilogy(diversityScore(idxOff), max(worstErr(idxOff), 1e-12), '-o', 'Color', offColor, ...
    'MarkerFaceColor', offColor, 'LineWidth', 1.2);
hold on;
hOn = semilogy(diversityScore(idxOn), max(worstErr(idxOn), 1e-12), '-s', 'Color', onColor, ...
    'MarkerFaceColor', onColor, 'LineWidth', 1.2);
hStar = semilogy(diversityScore(defaultSetting), max(worstErr(defaultSetting), 1e-12), 'p', ...
    'Color', 'k', 'MarkerFaceColor', 'y', 'MarkerSize', 14);
xl = [0, max(diversityScore) * 1.1];
hTol = semilogy(xl, [solvedTol, solvedTol], '--k', 'LineWidth', 1);
for c = 1:nSettings
    text(diversityScore(c), max(worstErr(c), 1e-12), sprintf('  %.2f', knob(c)), 'FontSize', 8);
end
grid on;
xlim(xl);
xlabel('Divergence: mean colony diversity');
ylabel('Convergence: worst error f_{best} - f^*');
title('Tradeoff over all runs (lower right is better)');
legend([hOff, hOn, hStar, hTol], {'Controller OFF (label: explore weight)', ...
    'Controller ON (label: plan length)', 'Default', 'Solved threshold'}, 'Location', 'northwest');

% Diversity along the run
subplot(1, 2, 2);
shown = idxOff(round(linspace(1, numel(idxOff), min(4, numel(idxOff)))));
shades = linspace(0.35, 1, numel(shown));
handles = gobjects(1, numel(shown) + 2);   % MATLAB object handles (Octave: numeric)
labels = cell(1, numel(shown) + 2);
for k = 1:numel(shown)
    handles(k) = plot(grid01, divCurve(:, shown(k)), 'Color', shades(k) * offColor, 'LineWidth', 1.2);
    hold on;
    labels{k} = sprintf('OFF, explore = %.2f', knob(shown(k)));
end
handles(end - 1) = plot(grid01, divCurve(:, defaultSetting), 'Color', onColor, 'LineWidth', 2);
labels{end - 1} = 'ON (default)';
handles(end) = plot(grid01, planCurve, '--k', 'LineWidth', 1.2);
labels{end} = 'Plan';
grid on;
ylim([0, 1]);
xlabel('Used budget (evaluations / maxFE)');
ylabel('Colony diversity (mean of all runs)');
title('Divergence along the run');
legend(handles, labels, 'Location', 'northeast');
