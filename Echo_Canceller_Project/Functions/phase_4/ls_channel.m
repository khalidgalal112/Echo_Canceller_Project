function h = ls_channel(x, d, N, lambda)
%LS_CHANNEL  (Regularised) least-squares estimate of an N-tap FIR channel.
%   h = ls_channel(x, d, N, lambda)
%   x      : reference samples x[n] (what the DAC really converts), M x 1
%   d      : microphone samples d[n] (ADC output), M x 1
%   N      : number of taps of the model
%   lambda : regularisation, lambda = 0 -> eq. (7), lambda > 0 -> eq. (8)
%   h      : N x 1 estimate,  h = (X'X + lambda*I)^-1 X' d
%
%   X is the M x N data matrix of eq. (5): column k holds x delayed by k
%   samples, with zeros before n = 0 (no input before the start).
    if nargin < 4, lambda = 0; end
    x = x(:);  d = d(:);  M = numel(x);
    assert(numel(d) == M, 'x and d must have the same length');
    assert(M >= N,        'need M >= N');
    X  = toeplitz(x, [x(1) zeros(1, N-1)]);      % M x N, lower-triangular corner
    G  = X' * X;                                  % N x N Gram matrix
    ws = warning('off', 'MATLAB:nearlySingularMatrix');
    warning('off', 'MATLAB:singularMatrix');
    h  = (G + lambda * eye(N)) \ (X' * d);        % normal equations
    warning(ws);
end