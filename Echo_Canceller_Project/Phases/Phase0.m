clear;
clc;
close all;          

thisDir = fileparts(mfilename('fullpath'));   % folder of this file (Phases)
addpath(fileparts(thisDir));                  % add project root so setup_paths can be found
paths   = setup_paths();                      % get project paths and add Functions to the path
%% Q1
fileA = fullfile(paths.audio, 'ResearcherA.wav');  
fileB = fullfile(paths.audio, 'ResearcherB.wav');  

[A, fr]  = audioread(fileA);     % read A from the Audio folder
[B, frB] = audioread(fileB);     % read B from the Audio folder
infoA = audioinfo(fileA);        % metadata of A
infoB = audioinfo(fileB);        % metadata of B
if fr ~= frB
    error('The two files have different sampling rates (%d and %d Hz).', fr, frB);
end
[A_samples, A_channels] = size(A);
[B_samples, B_channels] = size(B);
N = length(A);
if length(B) ~= N
    error('A and B have different lengths (%d and %d samples).', N, length(B));
end
% printing the outputs
fprintf('--Researcher A--\n');
fprintf('Sampling rate : %d Hz\n', fr);
fprintf('Samples : %d\n', A_samples);
fprintf('Channels : %d\n', A_channels);
fprintf('Duration : %.3f s (%.2f min)\n\n', A_samples/fr, A_samples/(fr*60));

fprintf('--Researcher B--\n');
fprintf('Sampling rate : %d Hz\n', frB);
fprintf('Samples : %d\n', B_samples);
fprintf('Channels : %d\n', B_channels);
fprintf('Duration : %.3f s (%.2f min)\n\n', B_samples/fr, B_samples/(fr*60));
% channels identical within one quantisation step -> keep first channel only
qA = 2/2^infoA.BitsPerSample;
if A_channels > 1
    dA = max(abs(A(:,1)-A(:,2)));
    fprintf('A: max|ch1-ch2| = %.3g, q = %.3g\n\n', dA, qA);
    if dA > qA
        warning('A: channels differ by more than one step, keeping channel 1 anyway.');
    end
    A = A(:,1);
end
qB = 2/2^infoB.BitsPerSample;
if B_channels > 1
    dB = max(abs(B(:,1)-B(:,2)));
    fprintf('B: max|ch1-ch2| = %.3g, q = %.3g\n\n', dB, qB);
    if dB > qB
        warning('B: channels differ by more than one step, keeping channel 1 anyway.');
    end
    B = B(:,1);
end
%% Q2
% get the time axis as column matrix
t = (0:N-1)'/fr;
% plotting 2 waveforms on time axis
figure;
plot(t, A); hold on; plot(t, B);
xlabel('Time (seconds)'); ylabel('Amplitude');
legend('Researcher A', 'Researcher B'); grid on;
% the sliding window 
[actA, t_A] = sliding_speech(A, fr);   % actA if 1 (true) then A speaks in that window
[actB, ~]  = sliding_speech(B, frB);  % actB if 1 (true) then B speaks in that window
% plotting the 2 signals
figure;
plot(t, A, 'b'); hold on; plot(t, B, 'r');
for k = find(actA)'
    xregion(t_A(k), t_A(k)+0.1, 'FaceColor','b','FaceAlpha',0.15);
end
for k = find(actB)'
    xregion(t_A(k), t_A(k)+0.1, 'FaceColor','r','FaceAlpha',0.15);
end
xlabel('Time (seconds)'); ylabel('Amplitude');
legend('Researcher A','Researcher B'); grid on;
% know if there was ovelap
overlap_windows = sum(actA & actB); % windows where both are speaking
if overlap_windows == 0
    fprintf('Speaking intervals do not overlap.\n\n');
else
    fprintf('Speaking intervals overlap.\n');
end
%% Q3
% get the one-sided spectrum to draw
[fA, mag_A] = onesided_spectrum(A, fr);
[fB, mag_B] = onesided_spectrum(B, fr);
% plotting from 0 to fr/2
figure;
plot(fA, mag_A, 'b'); hold on; plot(fB, mag_B, 'r');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Spectrum (0 to fr/2)'); legend('A', 'B'); grid on;
xlim([0 fr/2]);
% plotting from 0 to 1 kHz
figure;
plot(fA, mag_A, 'b'); hold on; plot(fB, mag_B, 'r');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Spectrum (0 to 1 kHz)'); legend('A', 'B'); grid on;
xlim([0 1000]);
%% Q4
% getting from each signal the segment to cut
Lseg = round(0.05*fr);  % 50 ms in number of samples
segA = A(round(66.600*fr)+(1:Lseg));
segB = B(round(173.075*fr)+(1:Lseg));
% Hann window lowers the dB level (fine for F0), zero padding only smooths the curve
[fsegA, magsegA] = onesided_spectrum(segA.*hann(Lseg), fr, 2^16);
[fsegB, magsegB] = onesided_spectrum(segB.*hann(Lseg), fr, 2^16);
% plots
t_ms = (0:Lseg-1)'/fr*1000;  % time axis of the piece in ms
figure;
plot(t_ms, segA, 'b');
xlabel('Time (ms)'); ylabel('Amplitude'); title('A segment waveform'); grid on;
figure;  % A spectrum (0 to 1.5 kHz)
plot(fsegA, magsegA, 'b');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); title('A segment spectrum'); grid on; xlim([0 1500]);
figure;
plot(t_ms, segB, 'r');
xlabel('Time (ms)'); ylabel('Amplitude'); title('B segment waveform'); grid on;
figure;  % B spectrum (0 to 1.5 kHz)
plot(fsegB, magsegB, 'r');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); title('B segment spectrum'); grid on; xlim([0 1500]);
% F0 estimates
F0p_A = f0_period(segA, fr);
F0p_B = f0_period(segB, fr);
F0h_A = f0_harmonics(fsegA, magsegA, 80);
F0h_B = f0_harmonics(fsegB, magsegB, 150);
fprintf('A: F0 period = %.1f Hz, F0 harmonics = %.1f Hz\n\n', F0p_A, F0h_A);
fprintf('B: F0 period = %.1f Hz, F0 harmonics = %.1f Hz\n\n', F0p_B, F0h_B);
%% Q5
% get the frequency axis and the energy
[fE_A, EA] = cumulative_energy(A, fr);
[fE_B, EB] = cumulative_energy(B, fr);
% plotting at logarithmic x-axis
figure;
semilogx(fE_A(2:end), 100*EA(2:end), 'b'); hold on;
semilogx(fE_B(2:end), 100*EB(2:end), 'r');
xline(3400, '--k', '3.4 kHz', 'LineWidth', 1.5);
xline(4000, '--k', '4 kHz',   'LineWidth', 1.5);
xlim([50 fr/2]);
xlabel('Frequency (Hz)'); ylabel('Cumulative energy (%)');
legend('A', 'B'); grid on;
% find 99% of energy lies below which frequency
iA = find(EA >= 0.99, 1);
iB = find(EB >= 0.99, 1);
fprintf('A: 99 %% of energy below %.0f Hz\n', fE_A(iA));
fprintf('B: 99 %% of energy below %.0f Hz\n', fE_B(iB));
% energy above 3.4 kHz = 1-E(3.4 kHz)
jA = find(fE_A >= 3400, 1); 
jB = find(fE_B >= 3400, 1);
fprintf('A: energy above 3.4 kHz = %.2f %%\n', 100*(1 - EA(jA)));
fprintf('B: energy above 3.4 kHz = %.2f %%\n\n', 100*(1 - EB(jB)));
%% Q6
Fa = 192000;  % fine-grid rate in Hz
Delta = 1/Fa;  % fine-grid step in seconds
Lup = Fa/fr;  % upsampling factor (must be an integer)
if mod(Lup,1) ~= 0
    error('Fa/fr = %g is not an integer.', Lup);
end
A_fine = my_interpolation(A, Lup);  % A on the fine grid
B_fine = my_interpolation(B, Lup);  % B on the fine grid
% scale to the required peak values
scale_A = 0.9/max(abs(A_fine));  % factor that gives peak 0.9
ac = A_fine*scale_A;  % far-end voice, peak 0.9
scale_B = 0.2/max(abs(B_fine));  % factor that gives peak 0.2
sc = B_fine*scale_B;  % near-end voice, peak 0.2
B_scaled = B(:)*scale_B;  % recorded B, same factor
t_fine = (0:length(sc)-1)'/Fa;  % time axis of fine grid (s)
t_original = (0:length(B_scaled)-1)'/fr;  % time axis of recorded samples (s)
% time plots: 20 ms (top) and first 1 ms (bottom)
start_time = 173.075;
figure;
for p = 1:2
    if p == 1, dur = 0.020; else, dur = 0.001; end
    ifn = (t_fine >= start_time) & (t_fine <= start_time + dur);  % fine-grid points in the interval
    ior = (t_original >= start_time) & (t_original <= start_time + dur);  % recorded samples in the interval
    subplot(2,1,p);  
    plot(1000*t_fine(ifn), sc(ifn), 'b'); hold on;  % continuous-time curve
    stem(1000*t_original(ior), B_scaled(ior), 'r');  % recorded samples
    xlabel('Time (ms)'); ylabel('Amplitude');
    title(sprintf('s_c(t), %g ms from t = %.3f s', 1000*dur, start_time));
    legend('Fine grid (plot)', 'Recorded samples (stem)'); grid on;
end
% spectra: |DFT|/N for both is equivalent to (1/fr)|DFT| and (1/Fa)|DFT| since N_sc ~ Lup*N_B
N_B  = length(B_scaled);  % samples of recorded B
N_sc = length(sc);   % samples of fine-grid sc
f_sc = (0:floor(N_sc/2))' * Fa/N_sc;  % frequency axis 0..Fa/2 (Hz)
Y_B  = fft(B_scaled); 
Y_sc = fft(sc);
Mag_B  = abs(Y_B(1:floor(N_B/2)+1)) / N_B;  % one-sided size, B
Mag_sc = abs(Y_sc(1:floor(N_sc/2)+1)) / N_sc;  % one-sided size, sc
% double all bins except DC (and last bin if length is even)
if mod(N_B,2)==0,  Mag_B(2:end-1)  = 2*Mag_B(2:end-1);  else, Mag_B(2:end)  = 2*Mag_B(2:end);  end
if mod(N_sc,2)==0, Mag_sc(2:end-1) = 2*Mag_sc(2:end-1); else, Mag_sc(2:end) = 2*Mag_sc(2:end); end
% the spectrum of the samples is periodic with period fr: extend it to 0..Fa/2 (images)
ff = mod(f_sc, fr);  % fold every frequency into 0..fr
ff(ff > fr/2) = fr-ff(ff > fr/2);
idxB = min(round(ff/(fr/N_B))+1, numel(Mag_B));  % matching bin of B's spectrum
Mag_B_ext = Mag_B(idxB);  % B's spectrum repeated up to Fa/2
figure;
plot(f_sc, 20*log10(max(Mag_sc, eps)), 'b'); hold on;
plot(f_sc, 20*log10(max(Mag_B_ext, eps)), 'r--');
xlim([0 Fa/2]);
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Spectrum: recorded B (periodic extension) vs s_c(t)');
legend('s_c(t) on the fine grid', 'recorded B (scaled)'); grid on;
% energy calculations
E_fine = Delta*sum(sc.^2);
E_original = (1/fr)*sum(B_scaled.^2);
P_sc = abs(Y_sc(1:floor(N_sc/2)+1)).^2;  % power per bin, one-sided
if mod(N_sc,2)==0, P_sc(2:end-1) = 2*P_sc(2:end-1); else, P_sc(2:end) = 2*P_sc(2:end); end
E_spec = Delta/N_sc * sum(P_sc);  % check: equals E_fine
E_high = Delta/N_sc * sum(P_sc(f_sc > fr/2));  % energy above fr/2
ratio_dB = 10*log10(max(E_high/E_spec, eps));  % fraction above fr/2 in dB
fprintf('Energy, fine grid = %.8g\n', E_fine);
fprintf('Energy, recorded samples = %.8g\n', E_original);
fprintf('Energy, from spectrum = %.8g\n', E_spec);
fprintf('Energy above fr/2 = %.4g (%.2f dB relative to total)\n\n', E_high, ratio_dB);
save_phase('phase0', 'B', 'fr', ...
    'fE_A', 'EA', 'fE_B', 'EB', 'ac', 'sc');                      
save_figures('phase0'); 





