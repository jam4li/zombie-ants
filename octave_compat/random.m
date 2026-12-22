function r = random(name, varargin)
%RANDOM  Minimal Octave stand-in for Statistics Toolbox random().
%   CCO only needs random('Normal', mu, sigma, n, m).
    if nargin < 1
        error('random: distribution name is required');
    end
    switch lower(char(name))
        case {'normal', 'norm', 'gaussian'}
            mu = varargin{1};
            sigma = varargin{2};
            if numel(varargin) == 2
                r = mu + sigma .* randn(size(mu + sigma));
            elseif numel(varargin) == 3 && numel(varargin{3}) > 1
                r = mu + sigma .* randn(varargin{3});
            else
                r = mu + sigma .* randn(varargin{3:end});
            end
        otherwise
            error('random: unsupported distribution "%s"', char(name));
    end
end
