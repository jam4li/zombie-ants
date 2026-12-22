function Fit = BenFunctions(X, FunIndex, Dim)
%BENFUNCTIONS  Comparison stand-in: always Schwefel f(8) on a feasible point.
%   FunIndex and Dim are ignored so CCO/THRO keep their own call signature.
    Fit = counted_schwefel_row(X);
end
