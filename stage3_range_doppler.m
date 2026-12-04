%% stage3_range_doppler.m
% STAGE 3: Velocity measurement with a frame of M chirps (range-Doppler map).
%
%   Fast time (inside one chirp)  -> range FFT    -> range bins
%   Slow time (chirp to chirp)    -> Doppler FFT  -> velocity bins
%
%   A target moving with velocity v changes its range by v*Tc between chirps,
%   so the phase of its range bin rotates by  dphi = 4*pi*v*Tc/lambda  per chirp.
%   The Doppler FFT turns this phase rotation into a peak:
%       v = k * lambda / (2*M*Tc)            (k = Doppler bin, after fftshift)
%   Unambiguous only while |dphi| < pi  ->  |v| < lambda/(4*Tc) = vmax.
%
%   Checks
%     1) Three targets (moving away, approaching, stationary) are found at the
%        correct range and velocity.
%     2) A target faster than vmax (60 m/s) aliases to 60 - 2*vmax = -37.4 m/s.
%
% Outputs: results/03_range_doppler.png, results/03_results.csv

clear; clc; close all;
p = radar_params(false);
if ~exist('results', 'dir'), mkdir('results'); end
rng(1);

M     = 128;                                      % chirps per frame
sigma = 0.05;                                     % receiver noise (std)
vres  = p.lambda / (2*M*p.Tc);                    % velocity resolution
fprintf('Frame: M = %d chirps, frame time = %.2f ms\n', M, M*p.Tc*1e3);
fprintf('Velocity resolution = %.2f m/s, vmax = +-%.1f m/s\n\n', vres, p.vmax);

%% 1) Three targets ------------------------------------------------------------
tg = struct('R', {30, 60, 85}, 'v', {10, -25, 0}, 'a', {1, 0.7, 0.5});
x  = fmcw_if(p, tg, M) + sigma*randn(p.N, M);
[Rax, vax, RD] = range_doppler(p, x, M);
RDdB = 20*log10(abs(RD) / max(abs(RD(:))));

% simple detector: take the largest peak, blank its neighbourhood, repeat
est = zeros(numel(tg), 2);
tmp = RDdB;
for n = 1:numel(tg)
    [~, idx] = max(tmp(:));
    [i, j]   = ind2sub(size(tmp), idx);
    est(n,:) = [Rax(i), vax(j)];
    tmp(max(i-3,1):min(i+3,end), max(j-4,1):min(j+4,end)) = -Inf;
end
est = sortrows(est, 1);                           % same order as the targets (by range)

fprintf('Target   true R   true v   |  est R   est v\n');
for n = 1:numel(tg)
    fprintf('  %d     %5.1f m  %+5.1f m/s |  %5.1f m  %+6.2f m/s\n', ...
            n, tg(n).R, tg(n).v, est(n,1), est(n,2));
end

%% 2) Velocity aliasing ----------------------------------------------------------
v_fast = 60;  R_fast = 40;
xa = fmcw_if(p, struct('R', R_fast, 'v', v_fast), M);
[~, ~, RDa] = range_doppler(p, xa, M);
[~, idx]  = max(abs(RDa(:)));
[ia, ja]  = ind2sub(size(RDa), idx);
v_alias_theory = v_fast - 2*p.vmax;
fprintf('\nTarget at %g m/s (beyond vmax) -> measured %.2f m/s (theory %.2f m/s)\n', ...
        v_fast, vax(ja), v_alias_theory);
fprintf('(its range reads %.0f m instead of %g m: the Doppler shift 2v/lambda = %.0f kHz\n', ...
        Rax(ia), R_fast, 2*v_fast/p.lambda/1e3);
fprintf(' is added to the beat frequency - range-Doppler coupling)\n\n');

%% Figure ------------------------------------------------------------------------
figure('Color', 'w', 'Position', [100 100 1200 450]);

subplot(1,2,1);
imagesc(vax, Rax, RDdB, [-60 0]); axis xy; colormap(gca, 'parula'); cb = colorbar;
ylabel(cb, 'dB'); hold on;
plot([tg.v], [tg.R], 'wo', 'MarkerSize', 14, 'LineWidth', 1.5);
xlabel('Velocity [m/s]  (+ = moving away)'); ylabel('Range [m]');
title(sprintf('(a) Range-Doppler map (M = %d chirps, Hann x Hann)', M));
legend('true targets', 'Location', 'northeast', 'TextColor', 'w', 'Color', 'none');

subplot(1,2,2);
prof = 20*log10(abs(RDa(ia,:)) / max(abs(RDa(ia,:))));
plot(vax, prof, 'b', 'LineWidth', 1.3); hold on;
xline(v_fast, 'r--', 'true +60 m/s', 'LabelVerticalAlignment', 'bottom');
xline([-p.vmax p.vmax], 'k:', {'-v_{max}', '+v_{max}'});
plot(vax(ja), 0, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(vax(ja)+2, -3, sprintf('measured %.1f m/s', vax(ja)));
grid on; xlim([-70 70]); ylim([-80 5]);
xlabel('Velocity [m/s]'); ylabel('Amplitude [dB]');
title(sprintf('(b) Velocity aliasing: %d m/s target', v_fast));

exportgraphics(gcf, fullfile('results', '03_range_doppler.png'), 'Resolution', 150);

%% Results table ------------------------------------------------------------------
Case   = {'target 1'; 'target 2'; 'target 3'; 'beyond vmax'};
True_R = [[tg.R].'; R_fast];
True_v = [[tg.v].'; v_fast];
Est_R  = [est(:,1); Rax(ia)];
Est_v  = [est(:,2); vax(ja)];
T = table(Case, True_R, True_v, Est_R, Est_v);
disp(T);
writetable(T, fullfile('results', '03_results.csv'));

%% Local function ------------------------------------------------------------------
function [Rax, vax, RD] = range_doppler(p, x, M)
% 2-D FFT: range FFT over fast time, Doppler FFT over slow time (both Hann).
[Rax, ~, X] = range_spectrum(p, x, p.N, 'hann');             % N/2 x M
wd  = window_vec('hann', M).';
RD  = fftshift(fft(X .* wd, M, 2), 2);                       % Doppler FFT along chirps
vax = (-M/2:M/2-1) * p.lambda / (2*M*p.Tc);
end
