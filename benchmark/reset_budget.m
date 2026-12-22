function reset_budget(maxFE, lb, ub)
%RESET_BUDGET  Start a new counted Schwefel evaluation budget.
    global CMP
    CMP = struct();
    CMP.maxFE = maxFE;
    CMP.nFE = 0;
    CMP.bestF = inf;
    CMP.bestX = [];
    CMP.lb = lb;
    CMP.ub = ub;
    CMP.historyFE = zeros(maxFE, 1);
    CMP.historyF = zeros(maxFE, 1);
    CMP.nHist = 0;
    CMP.stop = false;
end
