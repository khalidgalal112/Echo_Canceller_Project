%% Q17

Fa = 192000;
fs = 16000;
load('Data/phase1_results.mat', 'sc', 'OSR');
R = load('room_A.txt');
tau = R(:,1);
a = R(:,2);
delay_ms = tau * 1000;  % Convert delay to milliseconds

stem(delay_ms,a);
xlabel('Delay (ms)');
ylabel('Gain');
title('Room A Paths');
grid on;

t0 = min(tau);  % Calculate direct path delay
t0_ms = t0 * 1000;
samples = t0 * fs;
points = t0 * Fa;
fprintf('Delay in ms = %.4f\n',t0_ms);
fprintf('Delay in samples = %.4f\n',samples);
fprintf('Delay in grid points = %.2f\n',points);

%% Q18

hc = accumarray(round(tau*Fa)+1,a); % room impulse response

% Get the speech signal from 122 to 137 seconds

start_idx = round(122*Fa)+1;
end_idx = round(137*Fa);
sc_excerpt = sc(start_idx:end_idx);
y = conv(sc_excerpt,hc); %room effect on sound

% Listen to original and room output

x_audio = adc_model(sc_excerpt,OSR,[],Inf,1);
y_audio = adc_model(y,OSR,[],Inf,1);
soundsc(x_audio,fs);
pause(length(x_audio)/fs+1);
soundsc(y_audio,fs);
pause(length(y_audio)/fs+1);
delays = [1 30 300];% Test different delays for a two-path room

for i = 1:3

    d = delays(i)/1000;
    
    % Create two-path impulse response

    hc2 = accumarray(round([0;d]*Fa)+1,[1;0.7]);
    y = conv(sc_excerpt,hc2);    % Apply the two-path room
    audio = adc_model(y,OSR,[],Inf,1);
    t = (0:length(hc2)-1)/Fa*1000;

    figure;
    stem(t,hc2);
    xlabel('Time (ms)');
    ylabel('Gain');
    title(['Impulse Response - ',num2str(delays(i)),' ms']);
    grid on;

    % frequency response

    f = linspace(0,fs/2,200000);
    H = sqrt(1+0.7^2+1.4*cos(2*pi*f*d));

    figure;
    plot(f,20*log10(H));
    xlabel('Frequency (Hz)');
    ylabel('Magnitude (dB)');
    title(['Frequency Response - ',num2str(delays(i)),' ms']);
    grid on;
    soundsc(audio,fs);  % Listen to the output
    pause(length(audio)/fs+1);
end

%% Q19

% settings and the room

Fa = 192000;  % fine-grid rate (Hz)
fp = 7200; % audio band (Hz)
R = load('room_A.txt');  % room file
tau = R(:,1);  % delays (s) in column
a = R(:,2);  % gains in column

% Hc(f) from the formula Hc = sum( ai * exp(-j*2*pi*f*tau_i) )

f  = (0:8000)';  % frequencies 0 to fs/2 = 8 kHz (step 1 Hz) in column
Hf = exp(-1j*2*pi*f*tau.')*a;

% Hc(f) from the FFT of the impulse response on the grid

hc = accumarray(round(tau*Fa)+1, a); % impulse response on the fine grid
Hg = fft(hc, Fa);  % Fa points so that bin k is exactly k Hz
Hg = Hg(1:8001);  % keep 0 to 8000 Hz

% compare the two

fprintf('Max difference formula vs FFT: %.4f (largest |Hc| = %.2f)\n', max(abs(Hf - Hg)), max(abs(Hf)));
figure;
plot(f, 20*log10(abs(Hf)+eps), 'b'); hold on;
plot(f, 20*log10(abs(Hg)+eps), 'r--');
xlabel('Frequency (Hz)'); ylabel('|Hc(f)| (dB)');
title('Compare between Formula vs FFT');
legend('Formula', 'FFT of grid hc'); grid on;

% highest peak below fp

inband = f <= fp;  % frequencies up to 7200 Hz
[pk, i] = max(abs(Hf(inband)));  % biggest magnitude & where it is
fprintf('Highest peak below fp: %.3f (%.2f dB) at %d Hz\n', pk, 20*log10(pk), f(i));

% two-path room of gains [1 0.7], spacing 1 ms

tau2 = [0; 0.001];  % delays (s)
a2   = [1; 0.7];  % gains
H2 = exp(-1j*2*pi*f*tau2.')*a2;  % response by the formula

% notches (predicted vs measured)

k = 0:7;  % notches below 8 kHz
fk = 500 + 1000*k;  % predicted notch frequencies: (k+1/2)/1ms
Hk = abs(exp(-1j*2*pi*fk(:)*tau2.') * a2);  % |H| at those frequencies
fprintf('Predicted notch frequencies (Hz): %s\n', mat2str(fk));
fprintf('|H| at the notches: %s (expected 0.3)\n', mat2str(Hk.', 4));
fprintf('Smallest |H| over all frequencies: %.4f\n', min(abs(H2)));
hc2 = accumarray(round(tau2*Fa)+1, a2);  % same room on the fine grid
Hg2 = fft(hc2, Fa);  Hg2 = Hg2(1:8001);  % its FFT, bin k = k Hz
fprintf('Check with FFT at 500 Hz: %.4f, at 1500 Hz: %.4f\n', abs(Hg2(501)), abs(Hg2(1501)));

figure;
plot(f, 20*log10(abs(H2)), 'b'); hold on;
plot(fk, 20*log10(Hk), 'ro');  % red circles on the predicted notches
xlabel('Frequency (Hz)'); ylabel('|Hc(f)| (dB)');
title('Two-path room with spacing 1 ms'); grid on;

%% Q20

Fa = 192000;  f0 = 1000;  % fine-grid rate and cosine frequency (Hz)
R = load('room_A.txt');  % baseline room
tau = R(:,1);  a = R(:,2);  % delays (s) and gains
hc = accumarray(round(tau*Fa)+1, a);  % room impulse response on the fine grid

% apply a 1 kHz cosine to the room

t = (0:round(0.3*Fa)-1)'/Fa;  % time axis, 0.3 s
x = cos(2*pi*f0*t);  % input cosine, amplitude 1 & phase 0
y = conv(x, hc);  % room output
y = y(1:length(x));  % keep the same length as the input (need only the part during the input)

% measure amplitude and phase in steady state (0.1 s to 0.2 s)

w = t >= 0.1 & t < 0.2;  % window after the room has settled (100 full periods)
c = 2*mean(y(w).*exp(-1j*2*pi*f0*t(w)));  % complex amplitude of the 1 kHz component
amp_meas = abs(c);  % measured amplitude
ph_meas  = angle(c)*180/pi;  % measured phase in degrees

% compare with Hc(f0) from the formula

H0 = sum(a.*exp(-1j*2*pi*f0*tau));  % Hc(f0) with the exact delays
H0g = sum(a.*exp(-1j*2*pi*f0*round(tau*Fa)/Fa));  % Hc(f0) with the delays rounded to the grid
fprintf('Measured: amplitude = %.4f, phase = %.2f deg\n', amp_meas, ph_meas);
fprintf('Formula: |Hc| = %.4f, angle = %.2f deg\n', abs(H0), angle(H0)*180/pi);
fprintf('Grid: |Hc| = %.4f, angle = %.2f deg\n\n', abs(H0g), angle(H0g)*180/pi);

% whole signal: transient then steady state

figure;
plot(t*1000, x, 'b'); hold on; plot(t*1000, y, 'r');
xlim([0 150]);
xlabel('Time (ms)'); ylabel('Amplitude');
title('Whole Signal');
legend('Input', 'Output'); grid on;

% 3 ms in steady state, with the prediction |Hc|cos(2*pi*f0*t + angle(Hc))

s = t >= 0.1 & t < 0.103;
figure;
plot(t(s)*1000, x(s), 'b'); hold on;
plot(t(s)*1000, y(s), 'r');
plot(t(s)*1000, abs(H0)*cos(2*pi*f0*t(s) + angle(H0)), 'k--', 'LineWidth', 1.5);
xlabel('Time (ms)'); ylabel('Amplitude');
title('3 ms in steady state');
legend('Input', 'Output', 'Prediction from Hc(f0)'); grid on;

%% Q21

Fa = 192000;  f0 = 500;  % fine-grid rate & square-wave frequency (Hz)
N = Fa/f0;  % samples per period = 384
tau2 = [0; 0.001];  a2 = [1; 0.7];  % two-path room -> delays (s) & gains
hc2 = accumarray(round(tau2*Fa)+1, a2);  % room impulse response on the fine grid

% square wave (+1 for the first half period, -1 for the second half) & room output

t = (0:round(0.3*Fa)-1)';  % sample numbers, 0.3 s
x = ones(length(t), 1);  % start with all +1
x(mod(t, N) >= N/2) = -1;  % second half of every period = -1
t = t/Fa;  % now convert to seconds
y = conv(x, hc2);  % room output
y = y(1:length(x));  % keep the same length as the input

% prediction

k = [1 3 5 7 9];  % first five odd harmonics
fk = k*f0;  % their frequencies: 500, 1500, ... Hz
in_pred  = 4./(pi*k);  % Fourier series of a +-1 square wave: 4/(pi*k)
Hk = zeros(1,5);  % |Hc(fk)| from the formula
for m = 1:5
    Hk(m) = abs(sum(a2.*exp(-1j*2*pi*fk(m)*tau2)));
end
out_pred = in_pred.*Hk;  % output amplitude = input amplitude x |Hc|
% measurement in steady state (0.1 s to 0.2 s = 50 full periods)
w = t >= 0.1 & t < 0.2;
in_meas  = zeros(1,5);  out_meas = zeros(1,5);
for m = 1:5
    e = exp(-1j*2*pi*fk(m)*t(w));  % pick out the harmonic of frequency fk
    in_meas(m) = abs(2*mean(x(w).*e));  % amplitude at the input
    out_meas(m) = abs(2*mean(y(w).*e));  % amplitude at the output
end

% print everything side by side

fprintf('   f(Hz)   in_pred  in_meas   |Hc|   out_pred  out_meas\n');
for m = 1:5
    fprintf('%7d  %8.4f %8.4f %7.3f %8.4f %8.4f\n', fk(m), in_pred(m), in_meas(m), Hk(m), out_pred(m), out_meas(m));
end

% input and output over 6 ms (3 periods)

s = t >= 0.1 & t < 0.106;
figure;
plot(t(s)*1000, x(s), 'b'); hold on;
plot(t(s)*1000, y(s), 'r');
xlabel('Time (ms)'); ylabel('Amplitude');
title('500 Hz square wave through the two-path room');
legend('Input', 'Output'); grid on;

% harmonic amplitudes, input vs output

figure;
bar(fk, [in_meas; out_meas]');
xlabel('Frequency (Hz)'); ylabel('Amplitude');
title('First five odd harmonics');
legend('Input', 'Output'); grid on;






























%% Q23

Fa = 192000;  fs = 16000;  OSR = Fa/fs;  fp = 7200;
BD = 14;  BA = 14;
sos = design_lowpass('ellip', fp, fs-fp, Fa);   % used as rec and as aa
R = load('room_A.txt');  tau = R(:,1);  a = R(:,2);
hc0 = accumarray(round(tau*Fa)+1, a);  % room before scaling
rng(1);
M = 32000;  xn = 0.25*randn(M,1);  % training noise, rms 0.25

% room level (no quantisers, no sc, no noise)

xc = dac_model(xn, OSR, sos, Inf, 1);
d0 = adc_model(fftfilt(hc0, xc), OSR, sos, Inf, 1);
Px = mean(xn.^2);  Pd0 = mean(d0.^2);
factor = sqrt(Px/(Pd0*10^0.6));  % makes ERL = 6 dB
hc = hc0*factor;  % scaled room
fprintf('Room factor = %.4f\n', factor);

% AGC calibration with the same noise, p = 0

GD = agc_gain(xn, 0);
d1 = adc_model(fftfilt(hc, xc), OSR, sos, Inf, 1);  % microphone samples of the noise
GA = agc_gain(d1, 0);
fprintf('GD = %.4f, GA = %.4f\n', GD, GA);

% check with quantisers and AGC

xc2 = dac_model(xn, OSR, sos, BD, GD);
d2 = adc_model(fftfilt(hc, xc2), OSR, sos, BA, GA);
fprintf('ERL check = %.2f dB\n\n', 10*log10(Px/mean(d2.^2)));

% settings

D = 1600;  nb = 100;  sigma = 0.0152;  % 100 blocks of 100 ms = 10 s
a0 = round(122*Fa);
scfull = zeros((nb+1)*D*OSR, 1);  % block 0 (before the call) is silent
scfull(D*OSR+1 : D*OSR+2*Fa) = sc(a0+1 : a0+2*Fa);  % talker: first 2 s only

% find gcrit by bisection in dB (noise off here, so the test is clean)

lo = -20;  hi = 20;
while hi - lo > 0.5
    mid = (lo+hi)/2;
    d = howl_sim(10^(mid/20), 0, hc, scfull, sos, OSR, BD, BA, GD, GA, D, nb);
    lev = block_level(d, D);
    grows = mean(lev(91:100)) > mean(lev(26:30)) + 3 || mean(lev(91:100)) > -10;
    if grows, hi = mid; else, lo = mid; end
end
gcrit_dB = hi;
fprintf('gcrit = %.2f dB (between %.2f and %.2f dB)\n', gcrit_dB, lo, hi);

% four runs with noise

gdB_list = gcrit_dB + [-6 -1 1 3];
rng(2);
t_lev = ((1:nb)' - 0.5)*0.1;  % centre of every 100 ms frame
levs = zeros(nb, 4);  dall = cell(1, 4);
for i = 1:4
    dall{i} = howl_sim(10^(gdB_list(i)/20), sigma, hc, scfull, sos, OSR, BD, BA, GD, GA, D, nb);
    levs(:,i) = block_level(dall{i}, D);
end

figure;
plot(t_lev, levs);
xlabel('Time (s)'); ylabel('Level of d[n] (dB)');
title('Level of d[n], frames of 100 ms'); grid on;
legend('gcrit -6 dB', 'gcrit -1 dB', 'gcrit +1 dB', 'gcrit +3 dB');

% listen

for i = 1:4
    sound(dall{i}/max(abs(dall{i})), fs);  pause(11);
end

% frequency of the growing tone (run +3 dB, last 5 s)

seg = dall{4}(50*D+1:end);
nfft = 2^nextpow2(length(seg));
X = abs(fft(seg.*hann(length(seg)), nfft));
[~, im] = max(X(1:nfft/2+1));
f_howl = (im-1)*fs/nfft;

% growth rate (run +3 dB) -> fit a line from the lowest level to 3 dB below the maximum

lev = levs(:,4);
[~, i1] = min(lev(21:end));  i1 = i1 + 20;
i2 = find(lev >= max(lev)-3, 1);
if i2 > i1+2
    p = polyfit(t_lev(i1:i2), lev(i1:i2), 1);
    fprintf('Howling frequency = %.1f Hz, growth rate = %.1f dB/s\n', f_howl, p(1));
else
    fprintf('Howling frequency = %.1f Hz, growth too fast to fit\n', f_howl);
end

% highest peak of |Hc| below fp (scaled room)

f = (0:fp)';
Hc = exp(-1j*2*pi*f*tau.') * (a*factor);
[pk, ip] = max(abs(Hc));
fprintf('Highest peak of |Hc| = %.2f dB at %d Hz, so 1/peak = %.2f dB\n', 20*log10(pk), f(ip), -20*log10(pk));


