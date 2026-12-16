clear;
clc;
close all;

% Phase 3 - The channel seen by the canceller
% MATLAB R2021 compatible

thisDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(thisDir);
addpath(genpath(fullfile(projectDir, 'Functions')));
paths = setup_paths;

S1 = load(fullfile(paths.data, 'phase1_results.mat'));
S2 = load(fullfile(paths.data, 'phase2_results.mat'));

P = S1.P;
Fs = P.fs;
Fa0 = P.Fa;
OSR0 = P.OSR;
fp = P.fp;
aa = P.aa;
rec = P.rec;
BA = P.BA;
BD = P.BD;
GA = S2.GA;
GD = S2.GD;

roomFile = fullfile(paths.data, 'room_A.txt');
R = load(roomFile);
tau = R(:,1);
a = R(:,2);

%% Q24 - Derivation (write this explanation in the report)
% With quantisation disabled, no clipping, fixed gains, and zero noise,
% the DAC reconstruction filter, room convolution, and ADC anti-alias
% filter are all linear time-invariant operations on the fine grid.
% The DAC holds each input sample for OSR fine-grid samples. The room and
% the two filters are LTI. The ADC then samples the filtered signal every
% OSR samples. Therefore the cascade is an equivalent discrete-time LTI
% system and its output is d[n] = sum_k h[k] x[n-k].
% Its impulse response is h[n] = htot(n*Ts), where htot is the continuous-
% time equivalent impulse response of the DAC, room and ADC chain.
% Assumptions: fixed OSR and sampling phase; fixed filters and room;
% no quantisation, clipping, AGC adaptation, time variation or noise;
% linear DAC/ADC models; and zero initial filter states.

%% Q25 - Baseline room impulse response, no noise and no quantisation

Fa = Fa0;
OSR = OSR0;
hc = accumarray(round(tau*Fa)+1, a);

ximp = [1; zeros(4095,1)];
h = measure_channel(ximp, hc, OSR, rec, aa);

t = (0:length(h)-1)'/Fs*1000;
[~, idx] = max(abs(h));

figure;
stem(t, h, 'b');
hold on;
stem(tau*1000, a, 'r');
plot(t(idx), h(idx), 'ko', 'MarkerFaceColor', 'y');
xlabel('Time (ms)');
ylabel('Amplitude');
title('Q25 - Digital impulse response and analog room paths');
legend('h[n]', 'Analog room paths', 'Largest tap');
grid on;
xlim([0 max(t)]);

fprintf('\nQ25\n');
fprintf('Largest tap time = %.4f ms\n', t(idx));
fprintf('Largest tap value = %.6f\n', h(idx));
fprintf('Direct path delay = %.4f ms\n', tau(1)*1000);

%% Q26 - sound_system versus filter(h,1,x), with and without AA filter

rng(1);
x = 0.25*randn(32000,1);
h_with_aa = measure_channel(ximp, hc, OSR, rec, aa);
h_without_aa = measure_channel(ximp, hc, OSR, rec, []);

d_aa = sound_system(x, hc, [], 0, OSR, rec, aa, Inf, Inf, GA, GD);
y_aa = filter(h_with_aa, 1, x);
L = min(length(d_aa), length(y_aa));
d_aa = d_aa(1:L);
y_aa = y_aa(1:L);
diff_aa = 20*log10(norm(d_aa-y_aa)/(norm(y_aa)+eps));

d_noaa = sound_system(x, hc, [], 0, OSR, rec, [], Inf, Inf, GA, GD);
y_noaa = filter(h_without_aa, 1, x);
L = min(length(d_noaa), length(y_noaa));
d_noaa = d_noaa(1:L);
y_noaa = y_noaa(1:L);
diff_noaa = 20*log10(norm(d_noaa-y_noaa)/(norm(y_noaa)+eps));

fprintf('\nQ26\n');
fprintf('Difference with anti-alias filter = %.2f dB\n', diff_aa);
fprintf('Difference without anti-alias filter = %.2f dB\n', diff_noaa);

%% Q27 - Compare DTFT with the product of analog responses

f = linspace(0, Fs/2, 4096);
Ts = 1/Fs;
Hdigital = freqz(h, 1, 2*pi*f/Fs);
Hrec = freqz(rec, 2*pi*f/Fa);
Hroom = freqz(hc, 1, 2*pi*f/Fa);
Haa = freqz(aa, 2*pi*f/Fa);
Hanalog = sinc(f*Ts).*exp(-1j*pi*f*Ts).*Hrec.*Hroom.*Haa;

figure;
plot(f, 20*log10(abs(Hdigital)+1e-12), 'b');
hold on;
plot(f, 20*log10(abs(Hanalog)+1e-12), 'r--');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title('Q27 - Digital and analog frequency responses');
legend('DTFT of h[n]', 'Analog response product');
grid on;

%% Q28 - Two-path room, first 40 taps and zeros

tau2 = [0; 1e-3];
a2 = [1; 0.7];
hc2 = accumarray(round(tau2*Fa)+1, a2);
h2 = measure_channel(ximp, hc2, OSR, rec, aa);
h40 = h2(1:40);
z = roots(h40);

figure;
zplane(h40, 1);
title('Q28 - Zeros of the 40-tap channel');
grid on;

figure;
freqz(h40, 1, 4096, Fs);
title('Q28 - Frequency response of the 40-tap channel');

fprintf('\nQ28\n');
fprintf('Number of zeros = %d\n', length(z));
fprintf('Maximum zero magnitude = %.6f\n', max(abs(z)));

%% Q29 - Phase 2 scaled room, ERL, AGC check and microphone noise

% Phase 2 stores the scaled room impulse response in S2.hc.
hc_scaled = S2.hc;

% Measure h with ideal converters, without and with the Phase 2 AGC gains.
h_no_agc = measure_channel(ximp, hc_scaled, OSR, rec, aa);
h_agc = measure_channel_agc(ximp, hc_scaled, OSR, rec, aa, GD, GA);

L = min(length(h_no_agc), length(h_agc));
agc_difference = norm(h_no_agc(1:L)-h_agc(1:L))/(norm(h_no_agc(1:L))+eps);

% ERL from the channel norm, as requested in the question.
ERL_h = -20*log10(norm(h_no_agc));

% Training noise and its echo at the ADC output.
rng(1);
xtrain = 0.25*randn(32000,1);
d_clean = sound_system(xtrain, hc_scaled, [], 0, OSR, rec, aa, BA, BD, GA, GD);

% Adjust fine-grid microphone noise until output ENR is 30 dB.
sigma_v = 1e-3;
for k = 1:8
    rng(10);
    d_noisy = sound_system(xtrain, hc_scaled, [], sigma_v, OSR, rec, aa, BA, BD, GA, GD);
    noise_out = d_noisy - d_clean;
    ENR = 10*log10(mean(d_clean.^2)/(mean(noise_out.^2)+eps));
    sigma_v = sigma_v*10^((ENR-30)/20);
end

rng(10);
d_noisy = sound_system(xtrain, hc_scaled, [], sigma_v, OSR, rec, aa, BA, BD, GA, GD);
noise_out = d_noisy - d_clean;
ENR = 10*log10(mean(d_clean.^2)/(mean(noise_out.^2)+eps));

fprintf('\nQ29\n');
fprintf('Room scaling factor = %.6f\n', S2.factor);
fprintf('ERL from -20log10(norm(h)) = %.3f dB\n', ERL_h);
fprintf('Relative change when AGC gains are included = %.3e\n', agc_difference);
fprintf('Fine-grid microphone noise sigma_v = %.8f\n', sigma_v);
fprintf('Clean echo RMS at ADC output = %.8f\n', sqrt(mean(d_clean.^2)));
fprintf('Noise RMS at ADC output = %.8f\n', sqrt(mean(noise_out.^2)));
fprintf('Verified ENR = %.3f dB\n', ENR);

%% Q30 - Change fine-grid sampling frequency and compare with 768 kHz

rates = [64000 96000 192000 384000 768000];
h_rates = cell(1,length(rates));

for i = 1:length(rates)
    Fa = rates(i);
    OSR = Fa/Fs;

    rec_i = design_lowpass('ellip', fp, Fs-fp, Fa);
    aa_i = design_lowpass('ellip', fp, Fs-fp, Fa);

    hc_i = accumarray(round(tau*Fa)+1, a);
    h_rates{i} = measure_channel(ximp, hc_i, OSR, rec_i, aa_i);
end

href = h_rates{5};
figure;
hold on;
for i = 1:4
    plot(h_rates{i});
end
plot(href, 'k--', 'LineWidth', 1.5);
legend('64 kHz','96 kHz','192 kHz','384 kHz','768 kHz');
title('Q30 - Impulse responses for different fine-grid rates');
xlabel('Sample');
ylabel('Amplitude');
grid on;

fprintf('\nQ30\n');
for i = 1:4
    L = min(length(h_rates{i}),length(href));
    diff_db = 20*log10(norm(h_rates{i}(1:L)-href(1:L))/(norm(href(1:L))+eps));
    fprintf('Fa = %d kHz, OSR = %d, difference = %.3f dB\n', ...
        rates(i)/1000, rates(i)/Fs, diff_db);
end
 
% Save Phase 3 Results

h_true = h_agc(:);

save_phase('phase3', ...
    'h_true', ...
    'sigma_v', ...
    'ERL_h', ...
    'ENR', ...
    'agc_difference');

save_figures('phase3', 'overwrite', true); 