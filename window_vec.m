function w = window_vec(name, N)
%WINDOW_VEC  Column window vector of length N ('rect' or 'hann').
%   Written out explicitly so that no toolbox is needed.
switch lower(name)
    case 'rect'
        w = ones(N, 1);
    case 'hann'
        n = (0:N-1).';
        w = 0.5 - 0.5*cos(2*pi*n/(N-1));
    otherwise
        error('Unknown window: %s', name);
end
end
