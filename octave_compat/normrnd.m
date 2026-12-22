function r = normrnd(mu, sigma, varargin)
%NORMRND  Minimal Octave stand-in for the Statistics Toolbox function.
    if nargin < 2
        error('normrnd:mu and sigma are required');
    end
    if isempty(varargin)
        sz = size(mu + sigma);
        if isscalar(mu) && isscalar(sigma)
            sz = [1, 1];
        end
    elseif numel(varargin) == 1 && numel(varargin{1}) > 1
        sz = varargin{1};
    else
        sz = [varargin{:}];
    end
    r = mu + sigma .* randn(sz);
end
