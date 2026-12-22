function b = padarray(a, padsize, method, direction)
%PADARRAY  Minimal Octave stand-in for the Image Processing Toolbox function.
%   FTO only needs padarray(x, [0 pad], 'symmetric').
    if nargin < 3 || isempty(method)
        method = 'symmetric';
    end
    if nargin < 4 || isempty(direction)
        direction = 'both';
    end
    if ~(ischar(method) || isstring(method)) || ~strcmpi(char(method), 'symmetric')
        error('padarray: only symmetric padding is implemented');
    end
    padsize = padsize(:)';
    nd = max(ndims(a), numel(padsize));
    if numel(padsize) < nd
        padsize(end+1:nd) = 0;
    end
    b = a;
    for dim = 1:numel(padsize)
        p = padsize(dim);
        if p > 0
            b = pad_symmetric_dim(b, dim, p, direction);
        end
    end
end

function b = pad_symmetric_dim(a, dim, p, direction)
    n = size(a, dim);
    idx = 1:n;
    if any(strcmpi(direction, {'both', 'pre'}))
        idx = [mirror_indices(n, p, 'pre'), idx];
    end
    if any(strcmpi(direction, {'both', 'post'}))
        idx = [idx, mirror_indices(n, p, 'post')];
    end
    subs = repmat({':'}, 1, max(ndims(a), dim));
    subs{dim} = idx;
    b = a(subs{:});
end

function idx = mirror_indices(n, p, side)
    seq = [1:n, n:-1:1];
    period = 2 * n;
    idx = zeros(1, p);
    if strcmp(side, 'pre')
        raw = (1 - p):0;
    else
        raw = (n + 1):(n + p);
    end
    for k = 1:p
        m = mod(raw(k) - 1, period);
        if m < 0
            m = m + period;
        end
        idx(k) = seq(m + 1);
    end
end
