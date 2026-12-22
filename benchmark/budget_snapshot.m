function snap = budget_snapshot()
%BUDGET_SNAPSHOT  Best-so-far curve and final point of the current run.
    global CMP
    snap = struct();
    snap.nFE = CMP.nFE;
    snap.bestF = CMP.bestF;
    snap.bestX = CMP.bestX;
    used = 1:CMP.nHist;
    snap.feHistory = CMP.historyFE(used);
    snap.history = CMP.historyF(used);
end
