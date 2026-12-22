function snap = run_with_budget(runner, maxFE)
%RUN_WITH_BUDGET  Execute runner() until it finishes or the FE budget ends.
    lb = -500 * ones(1, 30);
    ub =  500 * ones(1, 30);
    reset_budget(maxFE, lb, ub);
    try
        runner();
    catch err
        if isempty(strfind(err.identifier, 'CMP:budget')) && isempty(strfind(err.message, 'Evaluation budget exhausted'))
            rethrow(err);
        end
    end
    snap = budget_snapshot();
end
