function [f, fStar, xStar] = schwefel(x)
%SCHWEFEL  Schwefel test function f(8) (vectorised, minimisation).
%
%   f = SCHWEFEL(x) evaluates
%       f(x) = sum_{i=1}^{n} -x_i * sin(sqrt(|x_i|))
%   for every row of x (one row = one solution, one column = one dimension)
%   and returns a column vector.
%
%   [f, fStar, xStar] = SCHWEFEL(x) also returns the global minimum value
%   for n = size(x, 2) dimensions and its location on [-500, 500]^n:
%       fStar = -418.982887272434 * n,   xStar_i = 420.968746...

    f = sum(-x .* sin(sqrt(abs(x))), 2);

    if nargout > 1
        n = size(x, 2);
        fStar = -418.982887272434 * n;
        xStar = 420.968746359982 * ones(1, n);
    end
end
