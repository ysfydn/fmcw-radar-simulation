function [R, A, X] = range_spectrum(p, x, Nfft, win)
%RANGE_SPECTRUM  Range FFT of a real IF signal.
%
%   [R, A, X] = range_spectrum(p, x, Nfft, win)
%     x     N-by-M IF samples (one column per chirp)
%     Nfft  FFT length (default N; larger values = zero padding)
%     win   'rect' (default) or 'hann'
%
%   R  range axis [m] for the first Nfft/2 bins (real sampling: only 0..fs/2 is used)
%   A  amplitude spectrum, scaled so that a tone of amplitude a gives a peak of a
%   X  complex one-sided spectrum (Nfft/2-by-M), needed for Doppler processing
%
%   Beat frequency -> range:  R = c*fb / (2*S)

N = size(x, 1);
if nargin < 3 || isempty(Nfft), Nfft = N; end
if nargin < 4 || isempty(win),  win  = 'rect'; end

w = window_vec(win, N);
Xfull = fft(x .* w, Nfft);
X = Xfull(1:Nfft/2, :);
A = 2*abs(X) / sum(w);                       % amplitude scaling

f = (0:Nfft/2-1).' * p.fs / Nfft;            % beat frequency [Hz]
R = p.c * f / (2*p.S);                       % range [m]
end
