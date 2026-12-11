%% Q25

Fs = 16000;
OSR = 12;
Fa = Fs * OSR;
R = load('room_A.txt');
tau = R(:,1);
a = R(:,2);
% Room impulse response
hc = accumarray(round(tau*Fa)+1, a);
% Digital impulse
x = [1; zeros(4095,1)];
% DAC without quantization or clipping
xs = repelem(x, OSR);
if isempty(rec)
    xc = xs;
else
    xc = sosfilt(rec, xs);
end
% Room
mc = conv(xc, hc);
% ADC without quantization or clipping
if isempty(aa)
    mf = mc;
else
    mf = sosfilt(aa, mc);
end
% Sampling
h = mf(1:OSR:end);
% Time axes in ms
t = (0:length(h)-1)/Fs*1000;
room_time = tau*1000;
% Find the largest tap
[~, idx] = max(abs(h));
% Plot both responses on the same axes
figure;
stem(t, h, 'b');
hold on;
stem(room_time, a, 'r');
plot(t(idx), h(idx), 'ko', 'MarkerFaceColor', 'y');
xlabel('Time (ms)');
ylabel('Amplitude');
title('Digital Impulse Response and Analog Room Paths');
legend('Digital Response', 'Analog Room Paths', 'Largest Tap');
grid on;
xlim([0 max(t)]);
fprintf('Largest tap time = %.4f ms\n', t(idx));
fprintf('Largest tap value = %.4f\n', h(idx));
fprintf('Direct path delay = %.4f ms\n', tau(1)*1000);

%% Q26

Fs = 16000;
OSR = 12;
Fa = Fs * OSR;
N = 32000;
rng(1);
x = 0.25 * randn(N,1);
R = load('room_A.txt');
tau = R(:,1);
a = R(:,2);
hc = accumarray(round(tau*Fa)+1, a);
%% Find h with AA filter
imp = [1; zeros(4095,1)];
xs = repelem(imp, OSR);
xc = sosfilt(rec, xs);
mc = conv(xc, hc);
mf = sosfilt(aa, mc);
h_aa = mf(1:OSR:end);
%% Find h without AA filter
h_noaa = mc(1:OSR:end);
%% Compare with AA filter
d1 = sound_system(x, hc, [], 0, OSR, rec, aa, BA, BD, GA, GD);
y1 = filter(h_aa, 1, x);
L = min(length(d1), length(y1));
d1 = d1(1:L);
y1 = y1(1:L);
diff1 = 20*log10(norm(d1-y1)/norm(y1));
%% Compare without AA filter
d2 = sound_system(x, hc, [], 0, OSR, rec, [], BA, BD, GA, GD);
y2 = filter(h_noaa, 1, x);
L = min(length(d2), length(y2));
d2 = d2(1:L);
y2 = y2(1:L);
diff2 = 20*log10(norm(d2-y2)/norm(y2));
fprintf('Difference with AA = %.2f dB\n', diff1);
fprintf('Difference without AA = %.2f dB\n', diff2);
%% Sound System
function d = sound_system(x, hc, sc, sigma_v, OSR, rec, aa, BA, BD, GA, GD)
    [xc,~,~] = dac_model(x, OSR, rec, BD, GD);
    mc = conv(xc, hc);
    if ~isempty(sc)
        mc(1:length(sc)) = mc(1:length(sc)) + sc(:);
    end
    mc = mc + sigma_v * randn(size(mc));
    d = adc_model(mc, OSR, aa, BA, GA);
end

%% Q27

Fs = 16000;
Fa = 192000;
Ts = 1/Fs;

% Frequency range
f = linspace(0, Fs/2, 4096);

% Response from h[n]
H1 = freqz(h, 1, 2*pi*f/Fs);

% Reconstruction filter response
if isempty(rec)
    Hrec = ones(size(f));
else
    Hrec = freqz(rec, 2*pi*f/Fa);
end

% Room response
Hc = freqz(hc, 1, 2*pi*f/Fa);

% Anti-aliasing filter response
if isempty(aa)
    Haa = ones(size(f));
else
    Haa = freqz(aa, 2*pi*f/Fa);
end

% Product of all responses
H2 = sinc(f*Ts) .* exp(-1j*pi*f*Ts) .* Hrec .* Hc .* Haa;

% Plot comparison
figure;
plot(f, 20*log10(abs(H1)+1e-12), 'b');
hold on;
plot(f, 20*log10(abs(H2)+1e-12), 'r--');

xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title('Q27 - Frequency Response Comparison');
legend('DTFT of h[n]', 'Product of Analog Responses');
grid on;

%% Q28

Fs = 16000;
OSR = 12;
Fa = Fs * OSR;
% Two-path room
tau = [0 1e-3];
a = [1 0.7];
hc = accumarray(round(tau(:)*Fa)+1, a(:));
% Impulse signal
x = [1; zeros(99,1)];
% DAC
xs = repelem(x, OSR);
if isempty(rec)
    xc = xs;
else
    xc = sosfilt(rec, xs);
en
% Room
mc = conv(xc, hc);
% ADC anti-aliasing filter
if isempty(aa)
    mf = mc;
else
    mf = sosfilt(aa, mc);
end
% Get h[n]
h = mf(1:OSR:end);
% Take first 40 taps
h40 = h(1:40);
% Calculate zeros
z = roots(h40);
figure;
zplane(h40, 1);
title('Zeros of the 40-tap Channel');
grid on;
figure;
freqz(h40, 1, 4096, Fs);
title('Frequency Response of the 40-tap Channel');


























%% Q30

Fs = 16000;
fp = 3400;   % Change it to your fp from Q9
R = load('room_A.txt');
tau = R(:,1);
a = R(:,2);
rates = [64000 96000 192000 384000 768000];
for i = 1:length(rates)
    Fa = rates(i);
    OSR = Fa/Fs;
    % Design the filters again
    [rec, ~] = design_lowpass('ellip', fp, Fs-fp, Fa);
    [aa, ~]  = design_lowpass('ellip', fp, Fs-fp, Fa);
    % Room impulse response
    hc = accumarray(round(tau*Fa)+1, a);
    % Input impulse
    x = [1; zeros(99,1)];
    xs = repelem(x, OSR);
    % DAC, room and ADC filters
    xc = sosfilt(rec, xs);
    mc = conv(xc, hc);
    mf = sosfilt(aa, mc);
    % Get h[n]
    h{i} = mf(1:OSR:end);
end
% Compare with 768 kHz
href = h{5};
figure;
hold on;
for i = 1:4
    plot(h{i});
end
plot(href, 'k--', 'LineWidth', 1.5);
legend('64 kHz','96 kHz','192 kHz','384 kHz','768 kHz');
title('Q30 - Impulse Response Comparison');
xlabel('Samples');
ylabel('Amplitude');
grid on;
% Calculate the difference
for i = 1:4
    N = min(length(h{i}), length(href));
    error_db = 20*log10(norm(h{i}(1:N)-href(1:N))/norm(href(1:N)));
    fprintf('Fa = %d kHz, Difference = %.2f dB\n', rates(i)/1000, error_db);
end