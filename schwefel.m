function f = schwefel(x)
%SCHWEFEL  Schwefel test function f(8).
%   f(x) = sum_{i=1}^{n} -x_i * sin(sqrt(|x_i|))
%
%   Domain (typical): [-500, 500]^n
%   Global minimum (approx.): f(x*) ≈ -418.9829*n at x_i* ≈ 420.9687

    f = sum(-x .* sin(sqrt(abs(x))), 2);
end
