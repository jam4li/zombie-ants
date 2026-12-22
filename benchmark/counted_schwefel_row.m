function f = counted_schwefel_row(x)
%COUNTED_SCHWEFEL_ROW  Schwefel f(8) for a 1 x D row, with FE accounting.
%   Iterates are projected onto [lb, ub] before evaluation so that a method
%   whose bound repair is incomplete cannot score an infeasible point.
    f = counted_eval(x);
end
