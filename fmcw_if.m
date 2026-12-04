function x = fmcw_if(p, targets, M)
%FMCW_IF  Real-valued IF (beat) signal of an FMCW radar, sampled at fs.
%
%   x = fmcw_if(p, targets)      one chirp,  x is N-by-1
%   x = fmcw_if(p, targets, M)   M chirps,   x is N-by-M (one column per chirp)
%
%   targets is a struct array with fields
%     R    initial range [m]
%     v    radial velocity [m/s], positive = moving away   (optional, default 0)
%     a    amplitude                                        (optional, default 1)
%     phi  extra phase [rad], e.g. random scattering phase  (optional, default 0)
%
%   Model: the transmitted chirp is  cos(2*pi*(fc*t + S*t^2/2)).  The echo is the
%   same chirp delayed by tau = 2R/c.  After the mixer and the low-pass filter only
%   the difference term remains:
%
%       x(t) = a*cos( 2*pi*S*tau*t  +  2*pi*fc*tau  -  pi*S*tau^2  +  phi )
%                     \___________/    \_________/     \________/
%                     beat frequency   carrier phase   residual video phase
%                     fb = S*tau       (used for       (tiny, constant)
%                                       Doppler)
%
%   The 77 GHz signal itself is never sampled; this is the signal the ADC sees.
%   Target motion is included through R(T) = R + v*T, where T = m*Tc + t is the
%   absolute time (m = chirp index, t = fast time inside the chirp).

if nargin < 3, M = 1; end
t = (0:p.N-1).' / p.fs;                      % fast time inside one chirp
x = zeros(p.N, M);

for k = 1:numel(targets)
    tg = targets(k);
    v   = getfield_default(tg, 'v',   0);
    a   = getfield_default(tg, 'a',   1);
    phi = getfield_default(tg, 'phi', 0);
    for m = 1:M
        T   = (m-1)*p.Tc + t;                % absolute time
        R   = tg.R + v*T;                    % range during this chirp
        tau = 2*R / p.c;                     % round-trip delay
        x(:,m) = x(:,m) + a*cos(2*pi*p.S*tau.*t + 2*pi*p.fc*tau - pi*p.S*tau.^2 + phi);
    end
end
end

function val = getfield_default(s, name, default)
if isfield(s, name) && ~isempty(s.(name))
    val = s.(name);
else
    val = default;
end
end
