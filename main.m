%% Zombie-Ant GA — balanced Convergence ↔ Divergence
%  Objective: Schwefel f(8)
%    f(x) = sum_{i=1}^{n} -x_i * sin(sqrt(|x_i|))
%    n = 30, bounds = [-500, 500]
%
%  Primary goal: highest tradeoff between Convergence and Divergence.
%  Ophiocordyceps behaviour supplies the novel mutation / elimination rule;
%  balance_controller adapts explore/exploit knobs each generation.

clear; clc; close all;

opts = struct();
opts.nDim = 30;
opts.lb = -500;
opts.ub = 500;
opts.popSize = 120;
opts.maxGen = 600;
opts.seed = 42;
opts.verbose = true;
opts.plotResult = true;

result = ga_zombie_ants(opts);

fprintf('\n========== Result ==========\n');
fprintf('Best fitness      : %.6f\n', result.bestF);
fprintf('Known approx opt  : %.6f\n', result.knownOptApprox);
fprintf('Absolute gap      : %.6f\n', abs(result.bestF - result.knownOptApprox));
fprintf('Mean diversity    : %.3f\n', mean(result.diversityHistory));
fprintf('Mean explore wt   : %.3f\n', mean(result.exploreHistory));
fprintf('Elapsed (s)       : %.2f\n', result.elapsed);

if opts.plotResult
    figure('Name', 'Zombie-Ant GA — Convergence/Divergence Balance', 'Color', 'w');

    subplot(2, 2, 1);
    plot(result.history, 'LineWidth', 1.5);
    grid on;
    xlabel('Generation');
    ylabel('Best fitness');
    title('Convergence (best-so-far)');
    yline(result.knownOptApprox, '--', 'Approx. optimum', ...
        'LabelHorizontalAlignment', 'left');

    subplot(2, 2, 2);
    plot(result.diversityHistory, 'LineWidth', 1.5);
    grid on;
    ylim([0, 1]);
    xlabel('Generation');
    ylabel('Diversity');
    title('Divergence signal (colony diversity)');

    subplot(2, 2, 3);
    plot(result.exploreHistory, 'LineWidth', 1.5); hold on;
    plot(1 - result.exploreHistory, 'LineWidth', 1.5);
    grid on;
    ylim([0, 1]);
    xlabel('Generation');
    ylabel('Weight');
    title('Explore vs Exploit tradeoff');
    legend('Divergence (explore)', 'Convergence (exploit)', 'Location', 'best');

    subplot(2, 2, 4);
    bar(result.bestX, 0.9);
    grid on;
    xlabel('Dimension i');
    ylabel('x_i^*');
    title(sprintf('Best solution (n = %d)', opts.nDim));
    yline(420.9687, '--r', 'x^* \approx 420.97');
end
