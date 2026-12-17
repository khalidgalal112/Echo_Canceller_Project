clear; clc; close all;

% Phase 3 - The channel seen by the canceller

thisDir = fileparts(mfilename('fullpath'));
addpath(fileparts(thisDir));                 % project root, so setup_paths is found
paths = setup_paths();

S1 = load(fullfile(paths.data, 'phase1_results.mat'));
S2 = load(fullfile(paths.data, 'phase2_results.mat'));

P   = S1.P;
Fs  = P.fs;   Fa = P.Fa;   OSR = P.OSR;   fp = P.fp;
aa  = P.aa;   rec = P.rec; BA = P.BA;     BD = P.BD;
GA  = S2.GA;  GD = S2.GD;
Ts  = 1/Fs;

R   = load(fullfile(paths.data, 'room_A.txt'));
tau = R(:,1);  a = R(:,2);
hc  = accumarray(round(tau*Fa)+1, a);        % baseline room on the fine grid

ximp = [1; zeros(4095,1)];                   % digital impulse

%% Q24 - Derivation (write it in the report)
fprintf('\nQ24\n');
% DAC hold + reconstruction filter, room and anti-alias filter are LTI.
% Both converters use the same clock, so one input sample x[k] gives
% x[k]*htot(t-kTs) at the sampler, and sampling at t = nTs gives
% d[n] = sum_k h[k] x[n-k], with h[n] = htot(nTs).
% Assumptions: fixed room, filters, OSR and sampling phase; no noise, no
% clipping; quantiser error treated as noise; zero initial states.

%% Q25 - Impulse response of the baseline room
fprintf('\nQ25\n');
h = measure_channel(ximp, hc, OSR, rec, aa);
t = (0:length(h)-1)'*Ts*1000;
[~, idx] = max(abs(h));

figure;
stem(t, h, 'b'); hold on;
stem(tau*1000, a, 'r');
plot(t(idx), h(idx), 'ko', 'MarkerFaceColor', 'y');
xlabel('Time (ms)'); ylabel('Amplitude');
title('Q25 - h[n] (blue) and analog room paths (red, unscaled)');
legend('h[n]', 'Analog paths', 'Largest tap'); grid on;
xlim([0 20]);

fprintf('Largest tap: n = %d, t = %.4f ms, value = %.6f\n', idx-1, t(idx), h(idx));
fprintf('Direct path delay = %.4f ms\n', tau(1)*1000);

%% Q26 - sound_system versus filter(h,1,x)
fprintf('\nQ26\n');
rng(1);
x = 0.25*randn(32000,1);

h_aa   = measure_channel(ximp, hc, OSR, rec, aa);
h_noaa = measure_channel(ximp, hc, OSR, rec, []);

d1 = sound_system(x, hc, [], 0, OSR, rec, aa, Inf, Inf, GA, GD);
y1 = filter(h_aa, 1, x);
L  = min(length(d1), length(y1));
diff_aa = 20*log10(norm(d1(1:L)-y1(1:L))/norm(y1(1:L)));

d2 = sound_system(x, hc, [], 0, OSR, rec, [], Inf, Inf, GA, GD);
y2 = filter(h_noaa, 1, x);
L  = min(length(d2), length(y2));
diff_noaa = 20*log10(norm(d2(1:L)-y2(1:L))/norm(y2(1:L)));

fprintf('Difference with AA filter    = %.2f dB\n', diff_aa);
fprintf('Difference without AA filter = %.2f dB\n', diff_noaa);

%% Q27 - DTFT of h[n] versus the analog responses
fprintf('\nQ27\n');
f = linspace(0, Fs/2, 4096);
Hdig  = freqz(h, 1, 2*pi*f/Fs);
Hrec  = freqz(rec, 2*pi*f/Fa);
Haa   = freqz(aa,  2*pi*f/Fa);
Hroom = a(:).' * exp(-1j*2*pi*tau(:)*f);  % Exact analog room response from the original paths
Hana  = sinc(f*Ts).*exp(-1j*pi*f*Ts).*Hrec.*Hroom.*Haa;

figure;
plot(f, 20*log10(abs(Hdig)+1e-12), 'b'); hold on;
plot(f, 20*log10(abs(Hana)+1e-12), 'r--');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Q27 - DTFT of h[n] and product of analog responses');
legend('DTFT of h[n]', 'Analog product'); grid on;

fprintf('Max difference = %.2f dB\n', max(abs(20*log10(abs(Hdig)+1e-12) - 20*log10(abs(Hana)+1e-12))));
% Differences come from aliasing of the sampled response near fs/2,
% the 4096-tap truncation of h, and the grid rounding of the delays.

%% Q28 - Two-path room: zeros of a 40-tap h[n]
fprintf('\nQ28\n');
tau2 = [0; 1e-3];  a2 = [1; 0.7];
hc2  = accumarray(round(tau2*Fa)+1, a2);
h2   = measure_channel(ximp, hc2, OSR, rec, aa);
h40  = h2(1:40);
z    = roots(h40);

figure;
zplane(h40, 1);
title('Q28 - Zeros of the 40-tap channel'); grid on;

figure;
freqz(h40, 1, 4096, Fs);
title('Q28 - Frequency response of the 40-tap channel');

zf = angle(z)*Fs/(2*pi);                      % zero angle in Hz
zf = sort(zf(zf > 0 & zf < Fs/2));

fprintf('Number of zeros = %d, max |z| = %.4f\n', length(z), max(abs(z)));
fprintf('Zero angles near notches (Hz): %s\n', mat2str(round(zf(zf < 4000)'), 5));
fprintf('Expected notches (Hz): 500 1500 2500 3500 ...\n');
% Stable because a FIR filter has no poles (only z^-k terms).

%% Q29 - ERL, AGC check and microphone noise
fprintf('\nQ29\n');
hc_s = S2.hc;                                 % scaled room from Phase 2

h_noagc = measure_channel(ximp, hc_s, OSR, rec, aa);
h_agc   = measure_channel_agc(ximp, hc_s, OSR, rec, aa, GD, GA);
agc_difference = norm(h_noagc - h_agc)/norm(h_noagc);
ERL_h = -20*log10(norm(h_noagc));

rng(1);
xtr = 0.25*randn(32000,1);

% ERL from signals (no quantisers, no noise)
y = sound_system(xtr, hc_s, [], 0, OSR, rec, aa, Inf, Inf, GA, GD);
ERL_sig = 10*log10(mean(xtr.^2)/mean(y.^2));

% ERL with quantisers and AGC (converters are gainless -> should be ~6 dB)
dq = sound_system(xtr, hc_s, [], 0, OSR, rec, aa, BA, BD, GA, GD);
ERL_q = 10*log10(mean(xtr.^2)/mean(dq.^2));

% Noise level for ENR = 30 dB (system is linear, so one step is enough)
sigma0 = 1e-3;
rng(10);
dn0   = sound_system(xtr, hc_s, [], sigma0, OSR, rec, aa, Inf, Inf, GA, GD);
v0    = dn0 - y;
ENR0  = 10*log10(mean(y.^2)/mean(v0.^2));
sigma_v = sigma0*10^((ENR0-30)/20);

rng(10);
dn  = sound_system(xtr, hc_s, [], sigma_v, OSR, rec, aa, Inf, Inf, GA, GD);
ENR = 10*log10(mean(y.^2)/mean((dn-y).^2));

% Same check with the real converters (quantisation error counted in v)
rng(10);
dnq = sound_system(xtr, hc_s, [], sigma_v, OSR, rec, aa, BA, BD, GA, GD);
ENR_q = 10*log10(mean(y.^2)/mean((dnq-y).^2));

fprintf('Room factor                 = %.6f\n', S2.factor);
fprintf('ERL from -20log10(||h||)    = %.3f dB\n', ERL_h);
fprintf('ERL from signals            = %.3f dB\n', ERL_sig);
fprintf('ERL with quantisers + AGC   = %.3f dB\n', ERL_q);
fprintf('Change of h with AGC gains  = %.3e (relative)\n', agc_difference);
fprintf('sigma_v (fine grid)         = %.8f\n', sigma_v);
fprintf('ENR (no quantiser)          = %.3f dB\n', ENR);
fprintf('ENR (with quantisers)       = %.3f dB\n', ENR_q);

%% Q30 - Different fine-grid rates, compared with 768 kHz
fprintf('\nQ30\n');
rates = [64 96 192 384 768]*1000;
hr = cell(1, numel(rates));

for i = 1:numel(rates)
    Fi   = rates(i);
    OSRi = Fi/Fs;
    reci = design_lowpass('ellip', fp, Fs-fp, Fi);
    aai  = design_lowpass('ellip', fp, Fs-fp, Fi);
    hci  = accumarray(round(tau*Fi)+1, a);
    hr{i} = measure_channel(ximp, hci, OSRi, reci, aai);
end

href = hr{end};
figure; hold on;
for i = 1:4, plot(0:99, hr{i}(1:100)); end
plot(0:99, href(1:100), 'k--', 'LineWidth', 1.5);
legend('64 kHz','96 kHz','192 kHz','384 kHz','768 kHz');
xlabel('n'); ylabel('Amplitude');
title('Q30 - h[n] for different fine-grid rates'); grid on;

for i = 1:4
    L = min(length(hr{i}), length(href));
    dd = 20*log10(norm(hr{i}(1:L)-href(1:L))/norm(href(1:L)));
    fprintf('Fa = %3d kHz (OSR = %2d): difference = %.2f dB\n', rates(i)/1000, rates(i)/Fs, dd);
end

%% Save

h_true = h_agc(:);

save_phase('phase3', ...
    'h_true', ...
    'sigma_v', ...
    'ERL_h', ...
    'ENR', ...
    'agc_difference');

save_figures('phase3', 'overwrite', true); 