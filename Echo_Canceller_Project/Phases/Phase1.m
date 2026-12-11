clear;
clc;
close all;

thisDir = fileparts(mfilename('fullpath'));   % folder of this file (Phases)
addpath(fileparts(thisDir));                  % add project root so setup_paths can be found
paths   = setup_paths();

% Load Phase 0 Results
 load('Data/phase0_results.mat');
%% Q7
% Given Parameters

sos = [0.5 0.5 0 1 0 0];
mc = [0.30 0.71 -0.42 0.95 -1.30 0.06 0.90 1.20]';
w = [0.1 -0.5 0.2 0.4 -0.3 0.05 0.25 -0.15 0.35 0.45]';

% DAC MODEL

[xc, xs] = dac_model([1; -0.5; 0.25], 3, [], Inf, 1);
print_row('xc', xc);
print_row('xs', xs);
xc = dac_model([1; -0.5; 0.25], 3, sos, Inf, 1);
print_row('xc', xc);
[~, ~, xq] = dac_model([0.3; -0.71; 1.2], 1, [], 3, 1.5);
print_row('xq', xq);

% ADC MODEL

d = adc_model(mc, 2, [], Inf, 1);
print_row('d', d);
d = adc_model(mc, 2, [], 3, 1);
print_row('d', d);
d = adc_model(mc, 2, sos, Inf, 1);
print_row('d', d);
d = adc_model(mc, 2, sos, 4, 1);
print_row('d', d);
d = adc_model(mc, 2, [], 3, 2);
print_row('d', d);

% AGC GAIN

G1 = agc_gain(w, 0.1);
G2 = agc_gain(w, 0.3);
G3 = agc_gain(w, 0);
print_row('G', [G1 G2 G3]);
 fprintf("end of question 7\n");


%% Q8
Fa = 192000;                 % fine-grid rate
fs = 8000;                   % sampling rate to test
OSR = Fa/fs;                 % OSR = 24: keep 1 point out of every 24
f0s = (1:2:9)*1000;          % tone frequencies in Hz
% generate the five tones (0.5 s, same phase) on the fine grid
tq = (0:round(0.5*Fa)-1)'/Fa;
y = zeros(length(tq), 5);
for k = 1:5
    y(:,k) = 0.5*cos(2*pi*f0s(k)*tq);
end
% sampling at 8 kHz
xs = y(1:OSR:end, :);
ts = (0:size(xs,1)-1)'/fs;
% plot the first 2 ms of each tone and its samples
figure;
for k = 1:5
    subplot(5,1,k);
    plot(1000*tq(tq<=0.002), y(tq<=0.002,k), 'b'); hold on;
    stem(1000*ts(ts<=0.002), xs(ts<=0.002,k), 'r');
    xlabel('Time (ms)'); ylabel('Amplitude');
    title(sprintf('f0 = %d kHz', f0s(k)/1000)); grid on;
    legend('tone', 'samples', 'Location', 'eastoutside');
end
% tones that give identical samples (zero phase)
fprintf('Zero phase:\n');
for a = 1:5
    for b = a+1:5
        if max(abs(xs(:,a)-xs(:,b))) < 1e-9
            fprintf('  %d kHz and %d kHz: identical samples\n', f0s(a)/1000, f0s(b)/1000);
        end
    end
end
% same tones with phase phi = pi/3
phi = pi/3;
xp = zeros(size(xs));
for k = 1:5
    yk = 0.5*cos(2*pi*f0s(k)*tq + phi);
    xp(:,k) = yk(1:OSR:end);
end
fprintf('With phase phi = pi/3 (%.0f deg):\n', phi*180/pi);
fprintf('  1 vs 9 kHz max diff: %.2g -> still identical\n',    max(abs(xp(:,1)-xp(:,5))));
fprintf('  1 vs 7 kHz max diff: %.2g -> no longer identical\n', max(abs(xp(:,1)-xp(:,4))));
fprintf('  3 vs 5 kHz max diff: %.2g -> no longer identical\n', max(abs(xp(:,2)-xp(:,3))));
% frequency in [0, fs/2] that each sampled tone represents
for k = 1:5
    fapp = abs(f0s(k) - fs*round(f0s(k)/fs));   % distance to nearest multiple of fs
    fprintf('%d kHz appears at %d Hz\n', f0s(k)/1000, fapp);
end
% listen to the five sampled tones
for k = 1:5
    sound(xs(:,k), fs); pause(2);
end
% is cos(2*pi*f0*n/fs) periodic? periods for 1 kHz and 1.1 kHz
n = 0:400;
for f0 = [1000 1100]
    x = cos(2*pi*f0*n/fs);
    for P = 1:400
        if max(abs(x(1:end-P) - x(1+P:end))) < 1e-9
            fprintf('f0 = %d Hz: period = %d samples (%.2f ms)\n', f0, P, 1000*P/fs);
            break;
        end
    end
end
fprintf('end of question 8\n');
 
%% Q9

% find fp from the cumulative energy of Q5

f99_A = fE_A(find(EA >= 0.99, 1));  % frequency where A reaches 99 %
f99_B = fE_B(find(EB >= 0.99, 1));  % frequency where B reaches 99 %
fp = ceil(max(f99_A, f99_B)/100)*100;  % larger one keeps both voices; round UP to 100 Hz
fprintf('99%% of A below %.0f Hz, of B below %.0f Hz then fp = %d Hz\n', f99_A, f99_B, fp);

% cut the excerpt of B (122 s to 137 s)

exB = B(round(122*fr)+1 : round(137*fr));

% ideal low-pass at 3.4 kHz, 5 kHz, fp

cutoffs = [3400 5000 fp];
yB = zeros(length(exB), 3);  % one column per filtered version
for k = 1:3
    yB(:,k) = ideal_lowpass(exB, cutoffs(k), fr);
end

% listen to original, three filtered signals

sound(exB, fr); pause(16);  % original
for k = 1:3
    sound(yB(:,k), fr); pause(16);   % Filtered play 3.4k then 5k then fp
end
 fprintf("end of question 9\n");
%% Q10 - Aliasing


% Part 1: Alias-to-Signal Ratio

fs_values = [8000 12000 16000 24000];

% Cumulative energy of the actual sampler inputs
[f_ac, E_ac] = cumulative_energy(ac, Fa);
[f_sc, E_sc] = cumulative_energy(sc, Fa);

fprintf('Alias-to-Signal Ratios:\n\n');

for k = 1:length(fs_values)

    fs = fs_values(k);
    f_half = fs/2;

    % Energy below Nyquist
    Eac_below = interp1(f_ac, E_ac, f_half);
    Esc_below = interp1(f_sc, E_sc, f_half);

    % Energy above Nyquist
    Eac_above = 1 - Eac_below;
    Esc_above = 1 - Esc_below;

    % ASR in dB
    ASR_ac = 10*log10(Eac_above/Eac_below);
    ASR_sc = 10*log10(Esc_above/Esc_below);

    fprintf('fs = %d Hz\n', fs);
    fprintf('ASR of ac = %.2f dB\n', ASR_ac);
    fprintf('ASR of sc = %.2f dB\n\n', ASR_sc);

end

% Part 2: Energy Comparison for sc(t)

Fa = 192000;
fs = 8000;
OSR = Fa/fs;

% Energy calculated from the fine-grid signal
E_fine = sum(sc.^2)/Fa;

% Sample sc(t) at 8 kHz
s8 = sc(1:OSR:end);

% Energy calculated from the sampled signal
E_samples = sum(s8.^2)/fs;

fprintf('Energy Comparison:\n');
fprintf('Fine-grid energy = %.8f\n', E_fine);
fprintf('Sampled energy   = %.8f\n', E_samples);


% Part 3: Listen to Researcher B sampled at 8 kHz

% Extract the excerpt from 122 to 137 seconds
idx_start = round(122*Fa) + 1;
idx_end = round(137*Fa);

sc_excerpt = sc(idx_start:idx_end);

% Sampling without anti-aliasing filter
s8_excerpt = sc_excerpt(1:OSR:end);

% Play the sampled signal
sound(s8_excerpt, fs);
 fprintf('end of question 10\n');
%% Q11

Rp = 1;  Rs = 40;  % passband loss & stopband loss (dB)
fp = 7200;  Fa = 192000;
fs_list = [8 12 16 24]*1000;  % four converter rates
fp_list = [fp 3400];  % fp from Q9 (7200 Hz)

% table of minimum orders

fprintf('fp(Hz)  fs(kHz)  fst(Hz)  n_Butter  n_Ellip\n');
for i = 1:2  % loop over the two fp values
    for j = 1:4  % loop over the four fs values
        fst = fs_list(j)-fp_list(i);  % stopband edge = fs - fp
        if fst <= fp_list(i)  % where stopband starts before passband ends
            fprintf('%5d  %6d  %7d      -        -\n', fp_list(i), fs_list(j)/1000, fst);
        else
            [~, nb] = design_lowpass('butter', fp_list(i), fst, Fa);  % keep only the order now
            [~, ne] = design_lowpass('ellip',  fp_list(i), fst, Fa);
            fprintf('%5d  %6d  %7d   %5d   %5d\n', fp_list(i), fs_list(j)/1000, fst, nb, ne);
        end
    end
end

% design both filters for fs = 16 kHz, fp = 7.2 kHz

fst = 16000-fp;
[sosB, nB] = design_lowpass('butter', fp, fst, Fa);
[sosE, nE] = design_lowpass('ellip',  fp, fst, Fa);
fprintf('Butterworth -> order: %d, L = %d stages\n', nB, size(sosB,1));
fprintf('Elliptic -> order: %d, L = %d stages\n', nE, size(sosE,1));

% sos -> frequency responses

[HB, f] = freqz(sosB, 2^16, Fa);  % f -> frequency axis in Hz (0 to Fa/2)
HE = freqz(sosE, 2^16, Fa);
dB_B = 20*log10(abs(HB)+eps);  % magnitude in dB
dB_E = 20*log10(abs(HE)+eps);

% plot 0 to 24 kHz with every specification 

figure;
plot(f/1000, dB_B, 'b', f/1000, dB_E, 'r'); hold on;
plot([0 fp/1000], [-Rp -Rp], 'k--', 'LineWidth', 1.5);  % passband -> must stay above -1 dB
plot([fst/1000 24], [-Rs -Rs], 'k--', 'LineWidth', 1.5);  % stopband -> must stay below -40 dB
xlim([0 24]); ylim([-100 5]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Magnitude (0 to 24 kHz)');
legend('Butterworth','Elliptic','Specification'); grid on;

% zoom on the passband

figure;
plot(f, dB_B, 'b', f, dB_E, 'r'); hold on;
plot([0 fp], [-Rp -Rp], 'k--', 'LineWidth', 1.5);
xlim([0 fp]); ylim([-1.5 0.2]);
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Magnitude (0 to fp Hz)');
legend('Butterworth','Elliptic','Specification'); grid on;

 fprintf("end of question 11\n");
%% Q12
Fa = 192000;
fr = 48000;
% the three configurations
fs_list = [8000 16000 24000];
fp_list = [3400 7200 7200];
% excerpt of B (122 s to 137 s)
a = round(122*Fa)+1;   b = round(137*Fa);
ex = sc(a:b);                          % on the fine grid (no filter)
heard = cell(1,3);                     % the three sampled excerpts
ASR12 = zeros(3,2);                    % ASR with filter: rows = configs, cols = [ac sc]
for c = 1:3
    fs = fs_list(c);
    fp = fp_list(c);
    sos = design_lowpass('ellip', fp, fs-fp, Fa);   % elliptic AA filter (stopband edge fs-fp)
    acf = sosfilt(sos, ac);                         % filter on the fine grid
    scf = sosfilt(sos, sc);
    % alias-to-signal ratio, stored for Q16
    ASR12(c,:) = [alias_ratio(acf, fs, Fa), alias_ratio(scf, fs, Fa)];
    fprintf('fs = %d kHz -> ac: %.2f dB, sc: %.2f dB\n', fs/1000, ASR12(c,1), ASR12(c,2));
    % excerpt of the filtered B, sampled at fs (keep 1 point out of OSR = Fa/fs)
    heard{c} = scf(a:b);
    heard{c} = heard{c}(1:Fa/fs:end);
end
fprintf('end of question 12\n');
% listen: the fine-grid excerpt is brought to fr through the anti-aliasing filter flt
flt = design_lowpass('ellip', 20000, fr-20000, Fa);   % passband 20 kHz, stopband fr-20 kHz
sf = adc_model(ex, Fa/fr, flt, Inf, 1);
sf = sf / max(1, max(abs(sf)));                       % avoid clipping in sound()
sound(sf, fr); pause(20);                             % original (fine grid)
for c = 1:3
    y = heard{c} / max(1, max(abs(heard{c})));
    sound(y, fs_list(c)); pause(20);                  % 8, 16, 24 kHz with filter
end

 fprintf("end of question 12\n");
%% Q13

Fa = 192000;  fp = 7200;  fr = 48000;
fs_list = [16000 24000];  % the two converter rates
sosL = design_lowpass('ellip', 20000, fr-20000, Fa);   % filter for listening only
a = round(60*Fa)+1;  b = round(75*Fa);  % excerpt of A (60 s to 75 s) for listening
heard = cell(2,2);  % box for the 4 signals to listen to

for i = 1:2
    fs  = fs_list(i);  % current converter rate
    OSR = Fa/fs;  % 12 for 16 kHz, 8 for 24 kHz
    sos = design_lowpass('ellip', fp, fs-fp, Fa);  % elliptic filter for the band of Q9
    x = sosfilt(sos, ac);  % filter on the fine-grid
    x = x(1:OSR:end);  % ideal sampler
    xhold = repelem(x, OSR);  % zero-order hold -> each sample repeated OSR times
    xdac  = sosfilt(sos, xhold);  % reconstruction filter -> output of the DAC
    [f, P_hold] = psd_fft(xhold, Fa);  % PSD of the hold output
    [~, P_dac]  = psd_fft(xdac, Fa);  % PSD of the DAC output
    dB_hold = 10*log10(P_hold+eps);  % convert to dB
    dB_dac = 10*log10(P_dac+eps);
    ref = 10*log10(sinc(f/fs).^2);  % |sinc(f/fs)|^2 in dB
    ref = ref+max(dB_hold(f <= fp));  % shift to the level of the spectrum
    figure;
    plot(f/1000, dB_hold, 'b'); hold on; plot(f/1000, dB_dac, 'r'); hold on;
    plot(f/1000, ref, 'k--', 'LineWidth', 1);
    xlabel('Frequency (kHz)'); ylabel('PSD (dB)');
    title(sprintf('fs = %d kHz', fs/1000));
    legend('Hold output', 'DAC output', '|sinc(f/fs)|^2'); grid on;

   
    droop = 20*log10(sinc(fp/fs));  % droop of the hold at fp (dB)
    inband = f <= fp;  % bins of the band 0 to fp
    image = f >= fs-fp & f <= fs+fp;  % bins of the first image band
    img_hold = 10*log10(sum(P_hold(image))/sum(P_hold(inband)));  % before the filter
    img_dac = 10*log10(sum(P_dac(image))/sum(P_dac(inband)));  % after the filter
    fprintf('fs = %d kHz: droop at fp = %.2f dB\n', fs/1000, droop);
    fprintf('  image band: hold %.1f dB, DAC %.1f dB\n\n', img_hold, img_dac);
    s_hold = sosfilt(sosL, xhold(a:b));  % filter the excerpt before sampling to fr
    s_dac = sosfilt(sosL, xdac(a:b));
    heard{i,1} = s_hold(1:Fa/fr:end);  % sample at fr
    heard{i,2} = s_dac(1:Fa/fr:end);
    clear xhold xdac P_hold P_dac dB_hold dB_dac ref
end

% listen to the four outputs: 16 kHz hold, 16 kHz DAC, 24 kHz hold, 24 kHz DAC

for i = 1:2
    for j = 1:2
        y = heard{i,j};
        sound(y/max(abs(y)), fr); pause(20);
    end
end
 fprintf("end of question 13\n");
%% Q14

Fa = 192000;  % fine-grid rate
f0 = 1000;  % frequency where we measure the delay (Hz)
fs_list = [8000 16000 24000];  % the three configurations of Q12
fp_list = [3400 7200 7200];
types = {'butter', 'ellip'};  % the two filter types
results = zeros(2, 3, 3);  % results (type, config, column) in ms

for t = 1:2  % loop over the filter types

    for c = 1:3  % loop over the configurations
        fs = fs_list(c);
        fp = fp_list(c);
        sos = design_lowpass(types{t}, fp, fs-fp, Fa);  % filter (rec and aa are the same)
        tau_filter = filter_delay(sos, f0, Fa);  % delay of ONE filter (s)
        tau_hold = 1/(2*fs);  % hold delay = Ts/2 (s)
        tau_total = 2*tau_filter + tau_hold;  % rec filter + aa filter + hold (s)
        results(t,c,1) = 1000*tau_filter;  % store in ms
        results(t,c,2) = 1000*tau_hold;
        results(t,c,3) = 1000*tau_total;
    end

end

% print the table

fprintf('type     fs(kHz)  fp(Hz)  filter(ms)  hold(ms)  chain(ms)\n');
for t = 1:2
    for c = 1:3
        fprintf('%-7s  %6d  %6d  %9.4f  %8.4f  %9.4f\n', types{t}, fs_list(c)/1000, fp_list(c), results(t,c,1), results(t,c,2), results(t,c,3));
    end
end

 fprintf("end of question 14\n");

%% Q15

Fa = 192000;
fs = 16000;
OSR = Fa/fs;

aa = design_lowpass('ellip', 7200, 16000-7200, Fa);   % elliptic anti-aliasing filter (baseline)

% Sample the signal without quantization
x = adc_model(ac, OSR, aa, Inf, 1);


% ADC: SNR for different p and BA

p_values = [1e-1 1e-2 1e-3 1e-4 1e-5 1e-6 0];
BA_values = 8:2:16;

SNR_ADC = zeros(length(BA_values), length(p_values));

for i = 1:length(BA_values)
    for j = 1:length(p_values)

        B = BA_values(i);
        p = p_values(j);

        G = agc_gain(x, p);
        xq = adc_model(x, 1, [], B, G);   % quantiser only (x is already filtered and sampled)

        e = xq - x;
        SNR_ADC(i,j) = 10*log10(sum(x.^2)/sum(e.^2));

    end
end

% Plot SNR versus p

figure;
plot(1:length(p_values), SNR_ADC', '-o');

xticks(1:length(p_values));
xticklabels({'10^{-1}','10^{-2}','10^{-3}', ...
             '10^{-4}','10^{-5}','10^{-6}','0'});

xlabel('Clipping fraction p');
ylabel('SNR (dB)');
title('ADC SNR versus p');

legend('8 bits','10 bits','12 bits','14 bits','16 bits');
grid on;


% Find the best p for each BA

[best_SNR, best_index] = max(SNR_ADC, [], 2);
best_p = p_values(best_index);

for i = 1:length(BA_values)
    fprintf('BA = %d, best p = %g, SNR = %.2f dB\n', ...
        BA_values(i), best_p(i), best_SNR(i));
end

% Find minimum BA that achieves 60 dB

k = find(best_SNR >= 60, 1, 'first');

if isempty(k)
    disp('No BA reaches 60 dB');
    [~, k] = max(best_SNR);
end

BA = BA_values(k);
p_best = best_p(k);

fprintf('Selected BA = %d bits\n', BA);
fprintf('Selected p = %g\n', p_best);


% ADC SNR versus number of bits

BA_all = 4:16;
SNR_all = zeros(size(BA_all));

G = agc_gain(x, p_best);

for i = 1:length(BA_all)

    B = BA_all(i);
    xq = adc_model(x, 1, [], B, G);

    e = xq - x;
    SNR_all(i) = 10*log10(sum(x.^2)/sum(e.^2));

end

% Minimum BA (searched over 4..16, not only 8:2:16) that gives SNR >= 60 dB
kA = find(SNR_all >= 60, 1, 'first');
if isempty(kA)
    disp('No BA reaches 60 dB');
else
    BA = BA_all(kA);
    fprintf('Minimum BA over 4..16 = %d bits (SNR = %.2f dB, p = %g)\n', BA, SNR_all(kA), p_best);
end

SNR_theory = 6.02*BA_all + 1.76;

figure;
plot(BA_all, SNR_all, '-o');
hold on;
plot(BA_all, SNR_theory, '--');

xlabel('Number of bits');
ylabel('SNR (dB)');
title('Practical and theoretical ADC SNR');
legend('Practical SNR', 'Theoretical SNR');
grid on;


% DAC SNR versus number of bits

BD_values = 4:16;
SNR_DAC = zeros(size(BD_values));

Gd = agc_gain(x, p_best);

for i = 1:length(BD_values)

    B = BD_values(i);
    [xc, xs, xq] = dac_model(x, 1, [], B, Gd);

    e = xq - x;
    SNR_DAC(i) = 10*log10(sum(x.^2)/sum(e.^2));

end

figure;
plot(BD_values, SNR_DAC, '-o');

xlabel('Number of bits');
ylabel('SNR (dB)');
title('DAC SNR versus number of bits');
grid on;

% Find minimum BD that achieves 60 dB

kD = find(SNR_DAC >= 60, 1, 'first');

if isempty(kD)
    disp('No BD reaches 60 dB');
    BD = BD_values(end);
else
    BD = BD_values(kD);
    fprintf('Selected BD = %d bits\n', BD);
    fprintf('DAC SNR = %.2f dB\n', SNR_DAC(kD));
end


% Listening test

start_idx = round(60*fs) + 1;
end_idx = round(75*fs);

x_excerpt = x(start_idx:end_idx);

% Quantization with 1% clipping
G_listen = agc_gain(x_excerpt, 0.01);

[~, ~, xq4] = dac_model(x_excerpt, 1, [], 4, G_listen);
[~, ~, xq8] = dac_model(x_excerpt, 1, [], 8, G_listen);

% Quantization using selected p and BA
G_best = agc_gain(x_excerpt, p_best);
[~, ~, xq_best] = dac_model(x_excerpt, 1, [], BA, G_best);

soundsc(x_excerpt, fs);
pause(length(x_excerpt)/fs + 1);

soundsc(xq4, fs);
pause(length(xq4)/fs + 1);

soundsc(xq8, fs);
pause(length(xq8)/fs + 1);

soundsc(xq_best, fs);
pause(length(xq_best)/fs + 1);

% Listen to the 4-bit quantization error
error4 = xq4 - x_excerpt;
soundsc(error4, fs);
fprintf("end of question 15\n");
%% Q16
% ASR12 (alias-to-signal ratio with the elliptic filter) comes from Q12 above

cfg_fs = [8000 16000 24000];
cfg_fp = [3400 7200 7200];
Techo  = 0.064;              % echo length covered by the canceller (s)
fprintf('cfg fs(kHz) fp(Hz)   EA     EB    n_ell delay_ms ASR_ac(dB) ASR_sc(dB) rate_kbps taps  mult/s\n');
for c = 1:3
    fs_c = cfg_fs(c);  fp_c = cfg_fp(c);
    EfA = interp1(fE_A, EA, fp_c);               % fraction of A's energy in 0..fp
    EfB = interp1(fE_B, EB, fp_c);               % fraction of B's energy in 0..fp
    [~, n_e] = design_lowpass('ellip', fp_c, fs_c-fp_c, Fa);
    d_ms = results(2, c, 3);                     % elliptic chain delay from Q14
    rate = fs_c*BA/1000;                         % kbit/s
    taps = round(Techo*fs_c);
    fprintf('%d   %2d     %4d   %.4f %.4f  %d    %.3f    %7.2f    %7.2f      %3.0f    %4d  %.2e\n', ...
        c, fs_c/1000, fp_c, EfA, EfB, n_e, d_ms, ASR12(c,1), ASR12(c,2), rate, taps, taps*fs_c);
end
fprintf('end of question 16\n');


BA_selected = BA;
BD_selected = BD;
p_selected  = p_best;

Fa = 192000;
fs = 16000;
fp = 7200;
OSR = Fa/fs;
BA = 14;
BD = 14;
p  = 0;

aa  = design_lowpass('ellip', fp, fs-fp, Fa);
rec = aa;

P = struct('Fa', Fa, 'fs', fs, 'fp', fp, 'OSR', OSR, ...
           'aa', aa, 'rec', rec, 'BA', BA, 'BD', BD, 'p', p, ...
           'GA', [], 'GD', []);

save_phase('phase1', 'P', ...
    'BA_selected', 'BD_selected', 'p_selected');
save_figures('phase1', 'overwrite', true); 