function p = radar_params(verbose)
%RADAR_PARAMS  Derives the FMCW radar parameters from the system requirements.
%
%   Requirements (inputs)
%     range resolution     dR   <= 1 m
%     maximum range        Rmax >= 100 m
%     maximum |velocity|   vmax >= 45 m/s
%   Design choice
%     carrier frequency    fc = 77 GHz  (automotive radar band, 76-81 GHz)
%
%   Derivation (each parameter follows from one requirement)
%     B   = c / (2*dR)               ->  150 MHz
%     Tc <= lambda / (4*vmax)        ->  21.6 us  -> chosen 20 us (margin)
%     S   = B / Tc                   ->  7.5 MHz/us
%     fs >= 4*S*Rmax / c             ->  10 MHz   -> chosen 12 MHz (margin, real IF sampling)
%     N   = fs * Tc                  ->  240 samples per chirp
%
%   p = radar_params(true) also prints the derivation.

if nargin < 1, verbose = false; end

p.c = 3e8;                                   % speed of light [m/s]

% --- requirements -------------------------------------------------------
p.dR_req   = 1;                              % [m]
p.Rmax_req = 100;                            % [m]
p.vmax_req = 45;                             % [m/s]

% --- design choice ------------------------------------------------------
p.fc     = 77e9;                             % [Hz]
p.lambda = p.c / p.fc;                       % [m]  ~3.9 mm

% --- 1) bandwidth from range resolution ---------------------------------
p.B = p.c / (2*p.dR_req);                    % 150 MHz

% --- 2) chirp duration from maximum velocity ----------------------------
Tc_max = p.lambda / (4*p.vmax_req);          % 21.6 us (upper bound)
p.Tc   = 20e-6;                              % chosen: round value below the bound

% --- 3) chirp slope -----------------------------------------------------
p.S = p.B / p.Tc;                            % 7.5e12 Hz/s = 7.5 MHz/us

% --- 4) sampling rate from maximum range (real sampling: fb <= fs/2) -----
fs_min = 4*p.S*p.Rmax_req / p.c;             % 10 MHz (lower bound)
p.fs   = 12e6;                               % chosen: 20 % margin

% --- 5) samples per chirp -----------------------------------------------
p.N = round(p.fs * p.Tc);                    % 240

% --- resulting performance ----------------------------------------------
p.dR       = p.c / (2*p.B);                  % range resolution    [m]
p.Rmax     = p.fs*p.c / (4*p.S);             % maximum range       [m]
p.vmax     = p.lambda / (4*p.Tc);            % maximum |velocity|  [m/s]
p.binHz    = p.fs / p.N;                     % FFT bin spacing     [Hz]
p.Hz_per_m = 2*p.S / p.c;                    % beat frequency per metre [Hz/m]

% --- check that every requirement is met --------------------------------
assert(p.dR   <= p.dR_req,   'Range resolution requirement not met');
assert(p.Rmax >= p.Rmax_req, 'Maximum range requirement not met');
assert(p.vmax >= p.vmax_req, 'Maximum velocity requirement not met');

if verbose
    fprintf('\n=== FMCW radar parameters (derived from requirements) ===\n');
    fprintf('fc     = %6.1f GHz   (design choice), lambda = %.2f mm\n', p.fc/1e9, p.lambda*1e3);
    fprintf('B      = %6.1f MHz   from dR <= %g m     (B = c/2dR)\n', p.B/1e6, p.dR_req);
    fprintf('Tc     = %6.1f us    from |v| <= %g m/s  (Tc <= lambda/4vmax = %.1f us)\n', ...
            p.Tc*1e6, p.vmax_req, Tc_max*1e6);
    fprintf('S      = %6.2f MHz/us (S = B/Tc)\n', p.S/1e12);
    fprintf('fs     = %6.1f MHz   from Rmax >= %g m  (fs >= 4*S*Rmax/c = %.1f MHz)\n', ...
            p.fs/1e6, p.Rmax_req, fs_min/1e6);
    fprintf('N      = %6d       (N = fs*Tc)\n', p.N);
    fprintf('--- resulting performance ---\n');
    fprintf('dR     = %6.2f m    (required <= %g m)\n',   p.dR,   p.dR_req);
    fprintf('Rmax   = %6.1f m    (required >= %g m)\n',   p.Rmax, p.Rmax_req);
    fprintf('vmax   = %6.1f m/s  (required >= %g m/s)\n', p.vmax, p.vmax_req);
    fprintf('FFT bin spacing = %.0f kHz = %.2f m\n\n', p.binHz/1e3, p.binHz/p.Hz_per_m);
end
end
