function f = counted_schwefel_col(x, varargin)
%COUNTED_SCHWEFEL_COL  Schwefel f(8) for a D x 1 column (OOA / CEC style).
    f = counted_eval(x(:)');
end
