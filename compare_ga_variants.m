%% Plain GA vs Zombie-Ant GA on Schwefel f(8): independent-run statistics
%  Both variants use the same engine (ga_zombie_ants), population, budget and
%  seeds. The only difference is the mutation operator:
%    Plain GA      : classical polynomial mutation   (opts.useZombie = false)
%    Zombie-Ant GA : zombie-fungus operator          (opts.useZombie = true)

clear; clc; close all;

nRuns = 30;            % independent runs per variant
successTol = 1e-4;     % a run succeeds if f_best - f* < successTol

base = struct();
base.objective = @schwefel;
base.nDim = 30;
base.lb = -500;
base.ub = 500;
base.popSize = 120;
base.maxFE = 72000;
base.verbose = false;

names = {'Plain GA', 'Zombie-Ant GA'};
useZombie = [false, true];
nVariants = numel(names);

[~, fStar] = schwefel(zeros(1, base.nDim));
finalF = zeros(nRuns, nVariants);
meanDiversity = zeros(nRuns, nVariants);
runs = cell(nRuns, nVariants);

for v = 1:nVariants
    fprintf('Running %-14s', names{v});
    for r = 1:nRuns
        opts = base;
        opts.useZombie = useZombie(v);
        opts.seed = r;
        res = ga_zombie_ants(opts);

        finalF(r, v) = res.bestF;
        meanDiversity(r, v) = mean(res.diversityHistory);
        runs{r, v} = [res.feHistory, res.history];
        fprintf('.');
    end
    fprintf('\n');
end

%% Table
gap = finalF - fStar;
fprintf('\nSchwefel f(8), n = %d, global optimum f* = %.6f\n', base.nDim, fStar);
fprintf('%d runs per variant, %d evaluations per run\n\n', nRuns, base.maxFE);
fprintf('%-24s', 'f_best');
fprintf('%18s', names{:});
fprintf('\n');

rows = {'Best', min(finalF, [], 1); ...
        'Median', median(finalF, 1); ...
        'Mean', mean(finalF, 1); ...
        'Worst', max(finalF, [], 1); ...
        'Std', std(finalF, 0, 1)};
for k = 1:size(rows, 1)
    fprintf('%-24s', rows{k, 1});
    fprintf('%18.6f', rows{k, 2});
    fprintf('\n');
end

fprintf('%-24s', 'Median gap to f*');
fprintf('%18.3e', median(gap, 1));
fprintf('\n%-24s', 'Worst gap to f*');
fprintf('%18.3e', max(gap, [], 1));
fprintf('\n%-24s', sprintf('Success (gap < %.0e)', successTol));
fprintf('%17.0f%%', 100 * mean(gap < successTol, 1));
fprintf('\n%-24s', 'Mean diversity');
fprintf('%18.3f', mean(meanDiversity, 1));
fprintf('\n');

%% Convergence of every run
colors = [0.85, 0.33, 0.10; 0.00, 0.45, 0.74];
figure('Name', 'Plain GA vs Zombie-Ant GA', 'Color', 'w');
handles = gobjects(1, nVariants);   % MATLAB object handles (Octave: numeric)
for v = 1:nVariants
    for r = 1:nRuns
        curve = runs{r, v};
        h = semilogy(curve(:, 1), max(curve(:, 2) - fStar, 1e-12), ...
            'Color', colors(v, :), 'LineWidth', 0.8);
        hold on;
        if r == nRuns
            handles(v) = h;         % one legend entry per variant
        end
    end
end
grid on;
xlabel('Function evaluations');
ylabel('f_{best} - f^*');
title(sprintf('Schwefel f(8), n = %d: %d runs per variant', base.nDim, nRuns));
legend(handles, names, 'Location', 'southwest');
