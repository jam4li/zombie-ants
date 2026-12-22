function f = counted_eval(x)
%COUNTED_EVAL  Project, evaluate Schwefel, update the global budget state.
    global CMP
    if CMP.stop || CMP.nFE >= CMP.maxFE
        CMP.stop = true;
        error('CMP:budget', 'Evaluation budget exhausted');
    end

    x = reshape(x, 1, []);
    x = min(max(x, CMP.lb), CMP.ub);
    f = sum(-x .* sin(sqrt(abs(x))));

    CMP.nFE = CMP.nFE + 1;
    if f < CMP.bestF
        CMP.bestF = f;
        CMP.bestX = x;
    end
    CMP.nHist = CMP.nHist + 1;
    CMP.historyFE(CMP.nHist) = CMP.nFE;
    CMP.historyF(CMP.nHist) = CMP.bestF;

    if CMP.nFE >= CMP.maxFE
        CMP.stop = true;
        error('CMP:budget', 'Evaluation budget exhausted');
    end
end
