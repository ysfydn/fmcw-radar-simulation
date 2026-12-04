%% stage1_range_single_target.m
% STAGE 1: Range measurement of a single stationary target.
%
%   Signal chain:  chirp -> echo delayed by tau = 2R/c -> mixer + LPF
%                  -> beat tone fb = S*tau -> ADC (fs, N samples) -> FFT -> R = c*fb/(2S)
%
%   Checks
%     1) A 50 m target must give fb = 2.5 MHz and an FFT peak at bin 50 (= 50 m).
%     2) Edge cases
%        - target between two bins (50.5 m): straddle loss and +-0.5 m error
%        - zero padding: better peak location, but NOT better resolution
%        - target beyond Rmax (130 m): aliasing, a false target appears at 110 m
%
% Outputs: results/01_signal_chain.png, results/01_edge_cases.png, results/01_results.csv

clear; clc; close all;
p = radar_params(true);
if ~exist('results', 'dir'), mkdir('results'); end

%% 1) Single target at 50 m: analytic values vs FFT ------------------------
R0     = 50;
tau    = 2*R0 / p.c;
fb     = p.S * tau;
binIdx = fb / p.binHz;                       % expected FFT bin (0-based)

x = fmcw_if(p, struct('R', R0));
[Rax, A] = range_spectrum(p, x);
[~, k]   = max(A);
R_est    = Rax(k);

fprintf('Target at %.1f m:\n', R0);
fprintf('  tau = %.1f ns, fb = %.3f MHz, expected bin = %g\n', tau*1e9, fb/1e6, binIdx);
fprintf('  FFT peak at bin %d -> R = %.2f m\n\n', k-1, R_est);
assert(abs(R_est - R0) < 1e-9, 'Stage 1 check failed: wrong peak location');

%% Figure 1: signal chain ---------------------------------------------------
figure('Color', 'w', 'Position', [100 100 1200 360]);

% (a) Transmitted and received chirp in the time-frequency plane.
%     Delay is exaggerated (R = 600 m) so that the gap is visible.
subplot(1,3,1);
Rdemo  = 600;  taud = 2*Rdemo/p.c;
t      = linspace(0, p.Tc, 500);
f_tx   = p.S*t;
t_rx   = t(t >= taud);
f_rx   = p.S*(t_rx - taud);
plot(t*1e6, f_tx/1e6, 'b', 'LineWidth', 1.5); hold on;
plot(t_rx*1e6, f_rx/1e6, 'r', 'LineWidth', 1.5);
t0 = 12e-6;                                       % where the gaps are drawn
plot([t0 t0]*1e6, [p.S*(t0-taud) p.S*t0]/1e6, 'k', 'LineWidth', 1.2);
plot([t0-taud t0]*1e6, [1 1]*p.S*(t0-taud)/1e6, 'k', 'LineWidth', 1.2);
text(9.5, 28, sprintf('vertical: f_b = S\\tau = %.0f MHz', p.S*taud/1e6), 'FontSize', 9);
text(9.5, 16, sprintf('horizontal: \\tau = 2R/c = %.0f \\mus', taud*1e6), 'FontSize', 9);
grid on; xlabel('Time [\mus]'); ylabel('Frequency above f_c [MHz]');
title(sprintf('(a) TX / RX chirp (R = %d m, exaggerated)', Rdemo));
legend('TX', 'RX (echo)', 'Location', 'northwest');

% (b) IF signal for the 50 m target: a pure 2.5 MHz tone
subplot(1,3,2);
tsamp = (0:p.N-1).'/p.fs;
tfine = linspace(0, 4e-6, 2000).';
xfine = cos(2*pi*p.S*tau*tfine + 2*pi*p.fc*tau - pi*p.S*tau^2);
plot(tfine*1e6, xfine, 'Color', [0.6 0.6 0.6]); hold on;
sel = tsamp <= 4e-6;
plot(tsamp(sel)*1e6, x(sel), 'bo', 'MarkerSize', 4, 'MarkerFaceColor', 'b');
grid on; xlabel('Time [\mus]'); ylabel('x(t)'); ylim([-1.9 1.3]);
title(sprintf('(b) IF signal, R = %d m: f_b = %.1f MHz', R0, fb/1e6));
legend('continuous', sprintf('samples (f_s = %g MHz)', p.fs/1e6), 'Location', 'south');

% (c) Range spectrum
subplot(1,3,3);
plot(Rax, A, 'b.-'); hold on;
plot(R_est, A(k), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
grid on; xlabel('Range [m]'); ylabel('Amplitude'); xlim([0 p.Rmax]);
title(sprintf('(c) %d-point FFT: peak at %.0f m', p.N, R_est));

exportgraphics(gcf, fullfile('results', '01_signal_chain.png'), 'Resolution', 150);

%% 2) Edge cases ------------------------------------------------------------
Nzp = 4096;                                       % zero-padded FFT length

% (a) target exactly on a bin vs between two bins
x50  = fmcw_if(p, struct('R', 50));
x505 = fmcw_if(p, struct('R', 50.5));
[R1, A50]  = range_spectrum(p, x50);
[~,  A505] = range_spectrum(p, x505);
[~, k505]  = max(A505);
straddle_dB = -20*log10(max(A505)/max(A50));   % loss, positive dB

% (b) zero padding of the 50.5 m case
[Rz, A505z] = range_spectrum(p, x505, Nzp);
[~, kz]     = max(A505z);

% (c) target beyond Rmax
R_far = 130;
xfar  = fmcw_if(p, struct('R', R_far));
[Rf, Afar] = range_spectrum(p, xfar);
[~, kf]    = max(Afar);
R_alias_theory = 2*p.Rmax - R_far;               % folding around Rmax

% (d) estimation error over many ranges
Rtest = (5:0.02:115).';
err_N  = zeros(size(Rtest));
err_zp = zeros(size(Rtest));
for i = 1:numel(Rtest)
    xi = fmcw_if(p, struct('R', Rtest(i)));
    [ra, aa] = range_spectrum(p, xi);       [~, ii] = max(aa);
    [rz, az] = range_spectrum(p, xi, Nzp);  [~, jj] = max(az);
    err_N(i)  = ra(ii) - Rtest(i);
    err_zp(i) = rz(jj) - Rtest(i);
end

fprintf('Edge cases:\n');
fprintf('  50.5 m, N = %d       -> R = %.2f m, straddle loss = %.1f dB\n', p.N, R1(k505), straddle_dB);
fprintf('  50.5 m, Nfft = %d   -> R = %.2f m\n', Nzp, Rz(kz));
fprintf('  130 m (beyond Rmax) -> peak at %.1f m (theory 2*Rmax - R = %.0f m)\n', Rf(kf), R_alias_theory);
fprintf('  max |error| over 5-115 m: N = %d: %.2f m, Nfft = %d: %.3f m\n\n', ...
        p.N, max(abs(err_N)), Nzp, max(abs(err_zp)));

figure('Color', 'w', 'Position', [100 100 1100 750]);

subplot(2,2,1);
sel = R1 >= 44 & R1 <= 56;
stem(R1(sel), A50(sel), 'b', 'filled', 'MarkerSize', 4); hold on;
stem(R1(sel)+0.12, A505(sel), 'r', 'filled', 'MarkerSize', 4);
grid on; xlabel('Range [m]'); ylabel('Amplitude'); ylim([0 1.1]);
title(sprintf('(a) On a bin vs between bins (N = %d)', p.N));
legend('R = 50 m', 'R = 50.5 m', 'Location', 'northeast');
text(44.3, 0.95, sprintf('straddle loss %.1f dB', straddle_dB));

subplot(2,2,2);
selz = Rz >= 44 & Rz <= 56;
plot(Rz(selz), A505z(selz), 'r', 'LineWidth', 1.3); hold on;
stem(R1(sel), A505(sel), 'k', 'filled', 'MarkerSize', 4);
xline(50.5, '--k');
grid on; xlabel('Range [m]'); ylabel('Amplitude'); ylim([0 1.1]);
title(sprintf('(b) R = 50.5 m with zero padding (Nfft = %d)', Nzp));
legend(sprintf('Nfft = %d', Nzp), sprintf('N = %d bins', p.N), 'true range', 'Location', 'northeast');

subplot(2,2,3);
plot(Rf, Afar, 'b.-'); hold on;
xline(p.Rmax, 'k--', 'R_{max}');
plot(Rf(kf), Afar(kf), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(Rf(kf)-70, 0.9, sprintf('true 130 m -> shown at %.0f m', Rf(kf)));
grid on; xlabel('Range [m]'); ylabel('Amplitude'); xlim([0 125]); ylim([0 1.1]);
title('(c) Target beyond R_{max}: aliasing');

subplot(2,2,4);
plot(Rtest, err_N, 'b'); hold on;
plot(Rtest, err_zp, 'r', 'LineWidth', 1.2);
grid on; xlabel('True range [m]'); ylabel('Estimate - true [m]'); ylim([-0.7 0.7]);
title('(d) Range estimation error (zoom 40-60 m)'); xlim([40 60]);
legend(sprintf('N = %d (max %.2f m)', p.N, max(abs(err_N))), ...
       sprintf('Nfft = %d (max %.3f m)', Nzp, max(abs(err_zp))), 'Location', 'southeast');

exportgraphics(gcf, fullfile('results', '01_edge_cases.png'), 'Resolution', 150);

%% Results table --------------------------------------------------------------
Case    = {'on bin'; 'between bins'; 'between bins, zero padded'; 'beyond Rmax'};
True_m  = [50; 50.5; 50.5; R_far];
Est_m   = [R_est; R1(k505); Rz(kz); Rf(kf)];
Error_m = Est_m - True_m;
T = table(Case, True_m, Est_m, Error_m);
disp(T);
writetable(T, fullfile('results', '01_results.csv'));
