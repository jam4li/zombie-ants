%% Zombie-Ant GA on Schwefel f(8): one run with balance diagnostics
%  Objective:
%    f(x) = sum_{i=1}^{n} -x_i * sin(sqrt(|x_i|)),   n = 30,  x in [-500, 500]^n
%
%  Primary goal: highest balance between Convergence and Divergence.
%  The Ophiocordyceps behaviour is the GA's mutation + elimination operator
%  (zombie_fungus_operator); balance_controller steers explore vs exploit.
%
%  For statistics over many runs and the plain-GA baseline run
%  compare_ga_variants; for the controller on / off comparison run
%  balance_ablation.

clear; clc; close all;

opts = struct();
opts.objective = @schwefel;
opts.nDim = 30;
opts.lb = -500;
opts.ub = 500;
opts.popSize = 120;
opts.maxFE = 72000;        % objective evaluations (= 120 ants x 600 generations)
opts.seed = 42;
opts.verbose = true;

result = ga_zombie_ants(opts);

[~, fStar, xStar] = schwefel(result.bestX);
gap = result.bestF - fStar;

fprintf('\n========== Result ==========\n');
fprintf('Best fitness            : %.6f\n', result.bestF);
fprintf('Global optimum          : %.6f\n', fStar);
fprintf('Gap to optimum          : %.3e\n', gap);
fprintf('Max |x_i - x_i*|        : %.3e\n', max(abs(result.bestX - xStar)));
fprintf('Evaluations / gens      : %d / %d\n', result.nFE, result.nGen);
fprintf('Mean explore : exploit  : %.2f : %.2f\n', ...
    mean(result.exploreHistory), 1 - mean(result.exploreHistory));
fprintf('Mean diversity          : %.3f (planned %.3f)\n', ...
    mean(result.diversityHistory), mean(result.targetHistory));
inPlan = result.targetHistory > 0;      % divergence phase: the plan asks for diversity
explore = result.exploreHistory(inPlan);
fprintf('Diversity tracking error: %.3f (mean |measured - planned|, divergence phase)\n', ...
    mean(abs(result.diversityHistory(inPlan) - result.targetHistory(inPlan))));
fprintf('Explore inside limits   : %.0f%% of the divergence phase\n', ...
    100 * mean(explore > result.opts.exploreMin & explore < result.opts.exploreMax));
fprintf('Exploration%% : Exploitation%% (diversity-based) : %.1f : %.1f\n', ...
    mean(result.explorationPct), mean(result.exploitationPct));
fprintf('Elapsed (s)             : %.2f\n', result.elapsed);

%% Plots
fe = result.feHistory;
figure('Name', 'Zombie-Ant GA: Convergence / Divergence balance', 'Color', 'w', ...
    'Position', [100, 100, 1100, 780]);

subplot(2, 2, 1);
semilogy(fe, max(result.history - fStar, 1e-12), 'LineWidth', 1.5);
grid on;
xlabel('Function evaluations');
ylabel('f_{best} - f^*');
title('Convergence: gap to the optimum');

subplot(2, 2, 2);
plot(fe, result.diversityHistory, 'LineWidth', 1.5); hold on;
plot(fe, result.targetHistory, '--', 'LineWidth', 1.2);
grid on;
ylim([0, 1]);
xlabel('Function evaluations');
ylabel('Diversity');
title('Divergence: colony diversity');
legend('Measured', 'Planned', 'Location', 'northeast');

subplot(2, 2, 3);
plot(fe, result.exploreHistory, 'LineWidth', 1.5); hold on;
plot(fe, 1 - result.exploreHistory, 'LineWidth', 1.5);
grid on;
ylim([-0.05, 1.05]);
xlabel('Function evaluations');
ylabel('Weight');
title('Explore vs exploit weight');
legend('Explore (divergence)', 'Exploit (convergence)', 'Location', 'northeast');

subplot(2, 2, 4);
bar(result.bestX, 0.9); hold on;
plot([0, opts.nDim + 1], [xStar(1), xStar(1)], '--r', 'LineWidth', 1.2);
grid on;
xlim([0, opts.nDim + 1]);
ylim([opts.lb, opts.ub]);
xlabel('Dimension i');
ylabel('x_i');
title(sprintf('Best solution (dashed: optimum %.2f)', xStar(1)));
