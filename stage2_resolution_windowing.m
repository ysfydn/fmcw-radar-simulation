%% stage2_resolution_windowing.m
% STAGE 2: Two targets - range resolution and the effect of the window.
%
%   Theory: the FFT bin spacing is 1/Tc in frequency = c/(2B) = 1 m in range.
%   Two echoes add coherently, so whether they appear as two peaks also depends
%   on their relative phase (unknown in practice). Therefore:
%     (a,b) spectra averaged over random phases (like averaging many frames)
%           for targets 1.2 m and 0.7 m apart
%     (c)   single-shot probability of seeing two peaks vs separation
%     (d)   window trade-off: rectangular = narrow main lobe but high side lobes,
%           Hann = wider main lobe but low side lobes. A weak target next to a
%           strong one is hidden by rectangular side lobes and visible with Hann.
%
% Outputs: results/02_resolution_windowing.png, results/02_results.csv

clear; clc; close all;
p = radar_params(false);
if ~exist('results', 'dir'), mkdir('results'); end
rng(1);                                           % reproducible random phases
Nzp  = 4096;                                      % zero padding (smooth curves only)
wins = {'rect', 'hann'};
R1   = 40;                                        % first target [m]

%% (a,b) phase-averaged spectra ---------------------------------------------
seps_demo = [1.2 0.7];
nAvg = 500;
Pavg = cell(2, 2);                                % {separation, window}
for s = 1:2
    for w = 1:2
        P = 0;
        for n = 1:nAvg
            tg = struct('R', {R1, R1+seps_demo(s)}, 'phi', num2cell(2*pi*rand(1,2)));
            [Rz, A] = range_spectrum(p, fmcw_if(p, tg), Nzp, wins{w});
            P = P + A.^2;
        end
        Pavg{s, w} = sqrt(P / nAvg);
    end
end

%% (c) single-shot resolution probability -------------------------------------
seps   = (0.5:0.1:3).';
nTrial = 200;
prob   = zeros(numel(seps), 2);
for w = 1:2
    for s = 1:numel(seps)
        ok = 0;
        for n = 1:nTrial
            tg = struct('R', {R1, R1+seps(s)}, 'phi', num2cell(2*pi*rand(1,2)));
            [Rz, A] = range_spectrum(p, fmcw_if(p, tg), Nzp, wins{w});
            ok = ok + is_resolved(Rz, A, R1, R1+seps(s));
        end
        prob(s, w) = ok / nTrial;
    end
end
sep100 = [seps(find(prob(:,1) == 1, 1)), seps(find(prob(:,2) == 1, 1))];

%% (d) strong + weak target: side-lobe masking --------------------------------
R_strong = 20.5;  R_weak = 35;  a_weak = 0.01;    % weak target is -40 dB
sigma    = 2e-3;                                  % small receiver noise
tg = struct('R', {R_strong, R_weak}, 'a', {1, a_weak});
xm = fmcw_if(p, tg) + sigma*randn(p.N, 1);
Am = cell(1, 2);  level_weak = zeros(1, 2);  floor_dB = zeros(1, 2);
for w = 1:2
    [Rz, A] = range_spectrum(p, xm, Nzp, wins{w});
    Am{w} = 20*log10(A / max(A));
    [~, iw] = min(abs(Rz - R_weak));
    level_weak(w) = Am{w}(iw);
    around = (Rz > 30 & Rz < 33) | (Rz > 37 & Rz < 40);   % next to the weak target
    floor_dB(w) = median(Am{w}(around));
end

%% Print ---------------------------------------------------------------------
fprintf('Range bin spacing c/(2B) = %.2f m\n', p.dR);
fprintf('Single shot, two equal targets with random phase, always resolved from:\n');
fprintf('  rectangular: %.1f m     Hann: %.1f m\n', sep100);
fprintf('Weak target (-40 dB) at %g m next to a strong one at %g m:\n', R_weak, R_strong);
fprintf('  rectangular: target %.1f dB, surroundings %.1f dB -> %s\n', level_weak(1), floor_dB(1), ...
        ternary(level_weak(1) - floor_dB(1) > 6, 'visible', 'hidden'));
fprintf('  Hann       : target %.1f dB, surroundings %.1f dB -> %s\n\n', level_weak(2), floor_dB(2), ...
        ternary(level_weak(2) - floor_dB(2) > 6, 'visible', 'hidden'));

%% Figure --------------------------------------------------------------------
figure('Color', 'w', 'Position', [100 100 1100 750]);
col = {[0 0.35 0.8], [0.85 0.2 0.1]};
for s = 1:2
    subplot(2,2,s);
    for w = 1:2
        plot(Rz, Pavg{s,w} / max(Pavg{s,w}), 'Color', col{w}, 'LineWidth', 1.4); hold on;
    end
    xline(R1, 'k--'); xline(R1 + seps_demo(s), 'k--');
    grid on; xlim([36 46]); ylim([0 1.05]);
    xlabel('Range [m]'); ylabel('Normalised amplitude (rms)');
    title(sprintf('(%c) Two targets %.1f m apart (avg. of %d phases)', 'a'+s-1, seps_demo(s), nAvg));
    legend('rectangular', 'Hann', 'true ranges', 'Location', 'northwest');
end

subplot(2,2,3);
plot(seps, 100*prob(:,1), 'o-', 'Color', col{1}, 'LineWidth', 1.4, 'MarkerSize', 4); hold on;
plot(seps, 100*prob(:,2), 's-', 'Color', col{2}, 'LineWidth', 1.4, 'MarkerSize', 4);
xline(p.dR, 'k--', 'c/2B');
grid on; xlabel('Target separation [m]'); ylabel('Seen as two targets [%]'); ylim([0 105]);
title(sprintf('(c) Single shot, random phase (%d trials each)', nTrial));
legend('rectangular', 'Hann', 'Location', 'southeast');

subplot(2,2,4);
for w = 1:2
    plot(Rz, Am{w}, 'Color', col{w}, 'LineWidth', 1.1); hold on;
end
xline(R_weak, 'k--', 'weak target');
grid on; xlim([0 60]); ylim([-100 5]);
xlabel('Range [m]'); ylabel('Amplitude [dB]');
title('(d) Strong target + weak target (-40 dB)');
legend('rectangular', 'Hann', 'Location', 'northwest');

exportgraphics(gcf, fullfile('results', '02_resolution_windowing.png'), 'Resolution', 150);

%% Results table --------------------------------------------------------------
Window             = {'rectangular'; 'Hann'};
AlwaysResolved_m   = sep100(:);
WeakTarget_dB      = level_weak(:);
Surroundings_dB    = floor_dB(:);
T = table(Window, AlwaysResolved_m, WeakTarget_dB, Surroundings_dB);
disp(T);
writetable(T, fullfile('results', '02_results.csv'));

%% Local functions -------------------------------------------------------------
function ok = is_resolved(R, A, r1, r2)
% Two targets count as resolved if the two largest local maxima near them lie
% within 0.3 m of the true ranges and the dip between them is at least 3 dB.
sel = find(R >= r1 - 1.5 & R <= r2 + 1.5);
a   = A(sel);
isPk = [false; a(2:end-1) >= a(1:end-2) & a(2:end-1) > a(3:end); false];
pk  = sel(isPk);
ok  = false;
if numel(pk) < 2, return; end
[~, order] = sort(A(pk), 'descend');
two = sort(pk(order(1:2)));
if abs(R(two(1)) - r1) > 0.3 || abs(R(two(2)) - r2) > 0.3, return; end
dip = min(A(two(1):two(2)));
ok  = 20*log10(min(A(two)) / dip) >= 3;
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end
