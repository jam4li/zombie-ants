function compare_all_projects()
%% Compare Zombie-Ant GA with every project in ./projects on Schwefel f(8)
%  Protocol (best practice for stochastic optimisers):
%    - same problem: n = 30, x_i in [-500, 500], global minimum f* known
%    - same budget: 72 000 objective evaluations per run
%    - same seeds: 1 .. nRuns independent runs
%    - published population sizes of each competitor are kept
%    - convergence is plotted against function evaluations, not iterations
%    - every evaluated point is projected onto the box before scoring
%
%  All runs are intended for GNU Octave (Docker image gnuoctave/octave:latest).
%  Figures and tables are written to ./results/projects/.

clear; clc; close all;
warning('off', 'all');

root = pwd;
addpath(fullfile(root, 'benchmark'));
addpath(fullfile(root, 'octave_compat'));
outdir = fullfile(root, 'results', 'projects');
if exist(outdir, 'dir') ~= 7
    mkdir(outdir);
end

graphics_toolkit('gnuplot');
set(0, 'defaultfigurevisible', 'off');

nRuns = 30;
maxFE = 72000;
nDim = 30;
successTol = 1e-4;
preciseTol = 1e-8;
demoSeed = 42;
fStar = -418.982887272434 * nDim;
xStar = 420.968746359982;

algs = {
    struct('id', 'zombie', 'name', 'Zombie-Ant GA', 'project', ''), ...
    struct('id', 'cco',    'name', 'Cuckoo Catfish Optimizer (CCO)', 'project', 'projects/Cuckoo Catfish Optimizer'), ...
    struct('id', 'thro',   'name', 'Tianji Horse Racing (THRO)', 'project', 'projects/Tianji''s Horse Racing Optimization (THRO) 2025'), ...
    struct('id', 'ttao',   'name', 'Triangulation Topology (TTAO)', 'project', 'projects/Triangulation topology aggregation optimizer 2024'), ...
    struct('id', 'fto',    'name', 'Fourier Transform Optimizer (FTO)', 'project', 'projects/Fourier Transform Optimizer (FTO) 2026'), ...
    struct('id', 'ooa',    'name', 'Octopus Optimization (OOA)', 'project', 'projects/Octopus Optimization Algorithm (OOA) 2025')
};
nAlgs = numel(algs);
colors = [
    0.00, 0.45, 0.74;  % zombie
    0.85, 0.33, 0.10;  % cco
    0.47, 0.67, 0.19;  % thro
    0.49, 0.18, 0.56;  % ttao
    0.93, 0.69, 0.13;  % fto
    0.30, 0.75, 0.93   % ooa
];

finalF = zeros(nRuns, nAlgs);
elapsed = zeros(nRuns, nAlgs);
wrongGenes = zeros(nRuns, nAlgs);
nFE = zeros(nRuns, nAlgs);
gridFE = (1000:1000:maxFE)';
curves = zeros(numel(gridFE), nRuns, nAlgs);
bestX = cell(nRuns, nAlgs);

fprintf('Schwefel f(8), n = %d, f* = %.6f\n', nDim, fStar);
fprintf('%d independent runs, %d evaluations per run\n\n', nRuns, maxFE);

for a = 1:nAlgs
    fprintf('Running %-36s', algs{a}.name);
    for r = 1:nRuns
        [bestF, xBest, feHist, fHist, usedFE, tRun] = run_one(algs{a}, r, maxFE, nDim);
        finalF(r, a) = bestF;
        elapsed(r, a) = tRun;
        nFE(r, a) = usedFE;
        bestX{r, a} = xBest;
        if isempty(xBest)
            wrongGenes(r, a) = nDim;
        else
            wrongGenes(r, a) = sum(abs(xBest - xStar) > 50);
        end
        curves(:, r, a) = sample_curve(feHist, fHist, gridFE, bestF);
        fprintf('.');
    end
    fprintf('  median gap = %.3e\n', median(finalF(:, a) - fStar));
end

gap = finalF - fStar;

%% Summary table
fid = fopen(fullfile(outdir, 'summary.csv'), 'w');
fprintf(fid, 'algorithm,best,median,mean,worst,std,median_gap,worst_gap,success_1e-4,success_1e-8,mean_wrong_genes,mean_time_s,mean_FE\n');
fprintf('\n%-36s %12s %12s %12s %12s %10s %10s %8s %8s\n', ...
    'algorithm', 'best', 'median', 'mean', 'worst', 'std', 'med.gap', 'succ%', 'time');
for a = 1:nAlgs
    succ4 = 100 * mean(gap(:, a) < successTol);
    succ8 = 100 * mean(gap(:, a) < preciseTol);
    fprintf('%-36s %12.4f %12.4f %12.4f %12.4f %10.4f %10.3e %7.1f%% %7.2fs\n', ...
        algs{a}.name, min(finalF(:, a)), median(finalF(:, a)), mean(finalF(:, a)), ...
        max(finalF(:, a)), std(finalF(:, a)), median(gap(:, a)), succ4, mean(elapsed(:, a)));
    fprintf(fid, '%s,%.10f,%.10f,%.10f,%.10f,%.10f,%.6e,%.6e,%.2f,%.2f,%.3f,%.4f,%.1f\n', ...
        algs{a}.name, min(finalF(:, a)), median(finalF(:, a)), mean(finalF(:, a)), ...
        max(finalF(:, a)), std(finalF(:, a)), median(gap(:, a)), max(gap(:, a)), ...
        succ4, succ8, mean(wrongGenes(:, a)), mean(elapsed(:, a)), mean(nFE(:, a)));
end
fclose(fid);

%% Pairwise Wilcoxon signed-rank vs Zombie-Ant GA (same seeds)
fid = fopen(fullfile(outdir, 'pairwise_vs_zombie.csv'), 'w');
fprintf(fid, 'competitor,median_gap_competitor,median_gap_zombie,wins_zombie,ties,wins_competitor,wilcoxon_p,median_gap_ratio\n');
fprintf('\nPaired comparison against Zombie-Ant GA (Wilcoxon signed-rank on final gap)\n');
for a = 2:nAlgs
    [p, ~, winsZ, ties, winsC] = paired_wilcoxon(gap(:, 1), gap(:, a));
    ratio = median(gap(:, a)) / max(median(gap(:, 1)), realmin);
    fprintf('  vs %-32s  wins Z/tie/C = %2d/%2d/%2d   p = %.3e   median-gap ratio = %.3e\n', ...
        algs{a}.name, winsZ, ties, winsC, p, ratio);
    fprintf(fid, '%s,%.6e,%.6e,%d,%d,%d,%.6e,%.6e\n', ...
        algs{a}.name, median(gap(:, a)), median(gap(:, 1)), winsZ, ties, winsC, p, ratio);
end
fclose(fid);

%% Figure: all median convergence curves
figure('Name', 'All algorithms: median convergence', 'Color', 'w', 'Position', [40, 40, 980, 620]);
hold on;
for a = 1:nAlgs
    med = median(curves(:, :, a), 2);
    plot(gridFE, max(med - fStar, 1e-12), 'Color', colors(a, :), 'LineWidth', 2.0);
end
set(gca, 'YScale', 'log');
grid on;
xlabel('Function evaluations');
ylabel('Median gap  f_{best} - f^*');
title(sprintf('Schwefel f(8), n = %d: median of %d runs', nDim, nRuns));
legend(cellfun(@(s) s.name, algs, 'UniformOutput', false), 'Location', 'southwest');
print(gcf, fullfile(outdir, 'all_median_convergence.png'), '-dpng', '-r150');

%% Figure: final-gap box-style summary (sorted scatter + median)
figure('Name', 'Final gap of every run', 'Color', 'w', 'Position', [40, 40, 980, 520]);
hold on;
for a = 1:nAlgs
    xj = a + 0.08 * linspace(-1, 1, nRuns);
    semilogy(xj, max(gap(:, a), 1e-16), 'o', 'Color', colors(a, :), 'MarkerSize', 5);
    plot([a - 0.25, a + 0.25], max(median(gap(:, a)), 1e-16) * [1, 1], ...
        '-', 'Color', colors(a, :), 'LineWidth', 2.4);
end
set(gca, 'XTick', 1:nAlgs, 'XTickLabel', {'Zombie-Ant', 'CCO', 'THRO', 'TTAO', 'FTO', 'OOA'});
grid on;
ylabel('Final gap  f_{best} - f^*');
title(sprintf('Final gap of %d independent runs (bar = median)', nRuns));
print(gcf, fullfile(outdir, 'final_gap_by_algorithm.png'), '-dpng', '-r150');

%% Figure: success rate and mean runtime
figure('Name', 'Reliability and runtime', 'Color', 'w', 'Position', [40, 40, 980, 420]);
subplot(1, 2, 1);
succ = 100 * mean(gap < successTol, 1);
bar(succ, 0.65);
set(gca, 'XTickLabel', {'Zombie-Ant', 'CCO', 'THRO', 'TTAO', 'FTO', 'OOA'});
ylim([0, 110]);
ylabel(sprintf('Success rate (%%), gap < %.0e', successTol));
title('Reliability');
grid on;
for i = 1:nAlgs
    text(i, succ(i) + 3, sprintf('%.0f%%', succ(i)), 'HorizontalAlignment', 'center');
end
subplot(1, 2, 2);
bar(mean(elapsed, 1), 0.65);
set(gca, 'XTickLabel', {'Zombie-Ant', 'CCO', 'THRO', 'TTAO', 'FTO', 'OOA'});
ylabel('Mean wall time (s)');
title('Runtime for the same evaluation budget');
grid on;
print(gcf, fullfile(outdir, 'success_and_runtime.png'), '-dpng', '-r150');

%% Pairwise figures: each project against Zombie-Ant GA
for a = 2:nAlgs
    figure('Name', ['Zombie-Ant GA vs ' algs{a}.name], 'Color', 'w', 'Position', [40, 40, 1200, 480]);

    subplot(1, 2, 1);
    hold on;
    for r = 1:nRuns
        plot(gridFE, max(curves(:, r, a) - fStar, 1e-12), 'Color', 0.75 * colors(a, :) + 0.25, 'LineWidth', 0.7);
        plot(gridFE, max(curves(:, r, 1) - fStar, 1e-12), 'Color', 0.75 * colors(1, :) + 0.25, 'LineWidth', 0.7);
    end
    hC = plot(gridFE, max(median(curves(:, :, a), 2) - fStar, 1e-12), 'Color', colors(a, :), 'LineWidth', 2.2);
    hZ = plot(gridFE, max(median(curves(:, :, 1), 2) - fStar, 1e-12), 'Color', colors(1, :), 'LineWidth', 2.2);
    set(gca, 'YScale', 'log');
    grid on;
    xlabel('Function evaluations');
    ylabel('f_{best} - f^*');
    title(sprintf('Convergence: %d runs', nRuns));
    legend([hC, hZ], {algs{a}.name, 'Zombie-Ant GA'}, 'Location', 'southwest');

    subplot(1, 2, 2);
    hold on;
    semilogy(1:nRuns, max(gap(:, a), 1e-16), 'o-', 'Color', colors(a, :), 'LineWidth', 1.2, 'MarkerSize', 5);
    semilogy(1:nRuns, max(gap(:, 1), 1e-16), 's-', 'Color', colors(1, :), 'LineWidth', 1.2, 'MarkerSize', 5);
    grid on;
    xlabel('Independent run (seed)');
    ylabel('Final gap  f_{best} - f^*');
    title('Final gap per run');
    legend({algs{a}.name, 'Zombie-Ant GA'}, 'Location', 'northeast');

    print(gcf, fullfile(outdir, sprintf('vs_%s.png', algs{a}.id)), '-dpng', '-r150');
end

%% Demo solutions of seed 42: gene values
figure('Name', 'Best genes, seed 42', 'Color', 'w', 'Position', [40, 40, 1100, 720]);
for a = 1:nAlgs
    [~, xBest] = run_one(algs{a}, demoSeed, maxFE, nDim);
    subplot(2, 3, a);
    if isempty(xBest)
        xBest = nan(1, nDim);
    end
    bar(xBest, 0.9, 'FaceColor', colors(a, :));
    hold on;
    plot([0, nDim + 1], [xStar, xStar], '--r', 'LineWidth', 1.1);
    xlim([0, nDim + 1]);
    ylim([-500, 500]);
    grid on;
    title(algs{a}.name);
    xlabel('Dimension i');
    ylabel('x_i');
end
print(gcf, fullfile(outdir, 'seed42_best_genes.png'), '-dpng', '-r150');

save(fullfile(outdir, 'project_comparison.mat'), 'algs', 'finalF', 'gap', 'elapsed', ...
    'wrongGenes', 'nFE', 'curves', 'gridFE', 'fStar', 'nRuns', 'maxFE', 'successTol');

fprintf('\nWrote figures and tables to %s\n', outdir);
end

%% ----- helpers -----
function [bestF, xBest, feHist, fHist, usedFE, tRun] = run_one(alg, seed, maxFE, nDim)
    t0 = tic;
    if strcmp(alg.id, 'zombie')
        isolate_paths('');
        opts = struct();
        opts.objective = @schwefel;
        opts.nDim = nDim;
        opts.lb = -500;
        opts.ub = 500;
        opts.popSize = 120;
        opts.maxFE = maxFE;
        opts.seed = seed;
        opts.verbose = false;
        opts.useZombie = true;
        res = ga_zombie_ants(opts);
        bestF = res.bestF;
        xBest = res.bestX;
        feHist = res.feHistory;
        fHist = res.history;
        usedFE = res.nFE;
    else
        isolate_paths(alg.project);
        rand('seed', seed);
        randn('seed', seed);
        snap = run_with_budget(@() invoke_competitor(alg.id, maxFE), maxFE);
        bestF = snap.bestF;
        xBest = snap.bestX;
        feHist = snap.feHistory;
        fHist = snap.history;
        usedFE = snap.nFE;
    end
    tRun = toc(t0);
end

function invoke_competitor(id, maxFE)
    hugeIt = 10 * maxFE;
    switch id
        case 'cco'
            CCO_code(8, hugeIt, 50);
        case 'thro'
            THRO(8, hugeIt, 30);
        case 'ttao'
            TTAO(60, hugeIt, -500, 500, 30, @counted_schwefel_row);
        case 'fto'
            FTO(30, hugeIt, -500, 500, 30, @counted_schwefel_row);
        case 'ooa'
            OOA(1, @counted_schwefel_col, hugeIt, 30, 30, -500, 500, 8);
        otherwise
            error('Unknown competitor "%s".', id);
    end
end

function sampled = sample_curve(feHist, fHist, gridFE, fallback)
    sampled = fallback * ones(size(gridFE));
    if isempty(feHist)
        return;
    end
    feHist = feHist(:);
    fHist = fHist(:);
    j = 1;
    last = fHist(1);
    for k = 1:numel(gridFE)
        while j <= numel(feHist) && feHist(j) <= gridFE(k)
            last = fHist(j);
            j = j + 1;
        end
        sampled(k) = last;
    end
end

function [p, z, winsA, ties, winsB] = paired_wilcoxon(a, b)
    % Two-sided Wilcoxon signed-rank test on paired gaps. a is Zombie, b competitor.
    d = b(:) - a(:);          % positive => competitor worse (minimisation of gap)
    winsA = sum(d > 0);
    winsB = sum(d < 0);
    ties = sum(d == 0);
    d = d(d ~= 0);
    n = numel(d);
    if n == 0
        p = 1; z = 0;
        return;
    end
    [~, order] = sort(abs(d));
    ranks = zeros(n, 1);
    ranks(order) = 1:n;
    wPos = sum(ranks(d > 0));
    mu = n * (n + 1) / 4;
    sigma = sqrt(n * (n + 1) * (2 * n + 1) / 24);
    z = (wPos - mu) / max(sigma, eps);
    p = 2 * (1 - 0.5 * erfc(-abs(z) / sqrt(2)));  % two-sided normal approx
    p = min(max(p, 0), 1);
end
