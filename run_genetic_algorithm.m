%% Plain Genetic Algorithm on Schwefel f(8): the baseline
%  Same engine, population, budget and seed as main.m, but with the
%  zombie-fungus operator switched off: selection + SBX crossover +
%  classical polynomial mutation.
%
%  This is the case the assignment warns about: a plain GA can converge with
%  some genes in a wrong basin of f(8) and cannot repair them, so its answer
%  stays far from the global optimum (seed 42 below ends with 3 wrong genes).
%  Run main.m for the Zombie-Ant GA and compare_ga_variants.m for statistics
%  over many runs.

clear; clc; close all;

opts = struct();
opts.objective = @schwefel;
opts.nDim = 30;
opts.lb = -500;
opts.ub = 500;
opts.popSize = 120;
opts.maxFE = 72000;
opts.seed = 42;
opts.verbose = true;
opts.useZombie = false;    % plain GA

result = ga_zombie_ants(opts);

[~, fStar, xStar] = schwefel(result.bestX);
wrongGenes = sum(abs(result.bestX - xStar) > 50);

fprintf('\n========== Plain GA ==========\n');
fprintf('Best fitness            : %.6f\n', result.bestF);
fprintf('Global optimum          : %.6f\n', fStar);
fprintf('Gap to optimum          : %.3e\n', result.bestF - fStar);
fprintf('Genes in a wrong basin  : %d of %d\n', wrongGenes, opts.nDim);
fprintf('Mean diversity          : %.3f\n', mean(result.diversityHistory));
fprintf('Elapsed (s)             : %.2f\n', result.elapsed);

figure('Name', 'Plain GA on Schwefel f(8)', 'Color', 'w', 'Position', [100, 100, 1100, 420]);

subplot(1, 2, 1);
semilogy(result.feHistory, max(result.history - fStar, 1e-12), 'LineWidth', 1.5);
grid on;
xlabel('Function evaluations');
ylabel('f_{best} - f^*');
title('Plain GA: gap to the global optimum');

subplot(1, 2, 2);
bar(result.bestX, 0.9); hold on;
plot([0, opts.nDim + 1], [xStar(1), xStar(1)], '--r', 'LineWidth', 1.2);
grid on;
xlim([0, opts.nDim + 1]);
ylim([opts.lb, opts.ub]);
xlabel('Dimension i');
ylabel('x_i');
title(sprintf('Best solution (dashed: optimum %.2f)', xStar(1)));
