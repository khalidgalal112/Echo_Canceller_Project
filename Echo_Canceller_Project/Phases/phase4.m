clear;
clc;
close all;
rng(4);

thisDir = fileparts(mfilename('fullpath'));
addpath(fileparts(thisDir));
paths = setup_paths();

% Load previous phases
S0 = load(fullfile(paths.data, 'phase0_results.mat'), 'ac', 'sc');
S1 = load(fullfile(paths.data, 'phase1_results.mat'), 'P');
S2 = load(fullfile(paths.data, 'phase2_results.mat'), ...
    'hc', 'GD', 'GA', 'Fa', 'fs', 'OSR', 'aa', 'rec', 'BA', 'BD');
S3 = load(fullfile(paths.data, 'phase3_results.mat'), ...
    'h_true', 'sigma_v');

% Load Phase 3 results
h_true = S3.h_true(:);
sigma_v = S3.sigma_v;

% System parameters
Fa = S2.Fa;
fs = S2.fs;
OSR = S2.OSR;

N = 1024;
M = 32000;
sig_x = 0.25;
ENRdB = 30;


P = S1.P;
P.GD = S2.GD;
P.GA = S2.GA;
hc = S2.hc(:);

% Prepare speech signals
ac = S0.ac(:);
sc = S0.sc(:);

GF = agc_gain(adc_model(ac, OSR, P.aa, Inf, 1), 0);
x_far = adc_model(ac, OSR, P.aa, P.BA, GF);
s_near = adc_model(sc, OSR, P.aa, Inf, 1);

% Data segments
idxA_tr = round(60*fs) + (1:M).';
idxA_te = round(65*fs) + (1:M).';
idxB = round(122*fs) + (1:M).';

assert(length(x_far) >= max(idxA_te), ...
    'Far-end recording is too short.');

assert(length(s_near) >= max(idxB), ...
    'Near-end recording is too short.');

% True channel from Phase 3
Lh = numel(h_true);

if Lh > N
    fprintf('Energy beyond tap %d: %.1f dB\n', N, ...
        10*log10(sum(h_true(N+1:end).^2)/sum(h_true.^2)));
end

h_true = [h_true; zeros(max(0,N-Lh),1)];
h_true = h_true(1:N);

t_ms = (0:N-1).' / fs * 1e3;

%% Q31

x31 = [2; 1; -1; 2];
h31 = [0.5; 0.25];

X31 = toeplitz(x31, [x31(1) 0]);
d31 = X31 * h31;

XtX = X31' * X31;
Xtd = X31' * d31;

h31_hat = XtX \ Xtd;

v31 = [0.1; -0.1; 0.1; -0.1];
d31n = d31 + v31;

h31n_hat = XtX \ (X31' * d31n);

e31 = d31n - X31 * h31n_hat;
orth = X31' * e31;

disp('--- Q31 ---');
disp('X ='); disp(X31);
disp('X''X ='); disp(XtX);
disp('X''d (no noise) ='); disp(Xtd.');
disp('h_hat (no noise) ='); disp(h31_hat.');
disp('d (noisy) ='); disp(d31n.');
disp('X''d (with noise) ='); disp((X31' * d31n).');
disp('h_hat (noisy) ='); disp(h31n_hat.');
disp('e = d - X*h_hat ='); disp(e31.');
disp('X''*e ='); disp(orth.');

h_check_clean = ls_channel(x31, d31, 2, 0);
h_check_noisy = ls_channel(x31, d31n, 2, 0);

disp('Function check:');
disp([h_check_clean.'; h_check_noisy.']);

fprintf('CHECK Q31: |h_hat - h| = %.2e, |X''e| = %.2e\n', ...
    norm(h31_hat-h31), norm(orth));
fprintf('end of q 31 \n');

%% Q32

x = sig_x * randn(M, 1);

[~, ~, xq] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);

d = sound_system(x, hc, [], sigma_v, ...
    OSR, P.rec, P.aa, P.BA, P.BD, P.GA, P.GD);

% Remove channel tail for estimation
d_fit = d(1:length(xq));

assert(length(d_fit) == length(xq), ...
    'xq and d_fit must have the same length.');

hh = ls_channel(xq, d_fit, N, 0);

mis32 = mis_db(h_true, hh);

% Calculate effective noise power
y0 = filter(h_true, 1, xq);

Py = mean(y0.^2);
Pv_eff = mean((d_fit - y0).^2);

ENR_eff = 10*log10(Py / Pv_eff);

mis_th32 = 10*log10(N/(M-N-1)) - ENR_eff;

fprintf(['--- Q32 --- misalignment = %.2f dB | ' ...
    'theory = %.2f dB | ENR_eff = %.2f dB\n'], ...
    mis32, mis_th32, ENR_eff);
figure('Name', 'Q32');

subplot(3,1,1);
stem(t_ms, h_true, 'b', 'MarkerSize', 2);
hold on;
stem(t_ms, hh, 'r', 'MarkerSize', 2);
grid on;
xlabel('time (ms)');
ylabel('amplitude');
legend('h[n]', '\hat{h}[n]');
title(sprintf('Q32: estimate vs true channel, misalignment = %.1f dB', mis32));

subplot(3,1,2);
k = t_ms <= 8;
stem(t_ms(k), h_true(k), 'b', 'MarkerSize', 3);
hold on;
stem(t_ms(k), hh(k), 'r', 'MarkerSize', 3);
grid on;
xlabel('time (ms)');
ylabel('amplitude');
title('Zoom: first 8 ms');

subplot(3,1,3);
stem(t_ms, h_true - hh, 'k', 'MarkerSize', 2);
grid on;
xlabel('time (ms)');
ylabel('h - hhat');
title('Estimation error');
fprintf('end of q 32  \n');

%% Q33

% Use the same observation length
d_fit = d(1:length(xq));

tic;
Xw = toeplitz(xq, [xq(1) zeros(1, N-1)]);
t_build = toc;

tic;
h_pinv = pinv(Xw) * d_fit;
t_pinv = toc;

tic;
h_ne = (Xw' * Xw) \ (Xw' * d_fit);
t_ne = toc;

tic;
h_bs = Xw \ d_fit;
t_bs = toc;

tic;
h_xc = (Xw' * d_fit) / M / mean(xq.^2);
t_xc = toc;

tic;
h_ls = ls_channel(xq, d_fit, N, 0);
t_ls = toc;

T_total = [t_build+t_pinv, ...
           t_build+t_ne, ...
           t_build+t_bs, ...
           t_build+t_xc, ...
           t_ls];

names = {'pinv(X)*d', 'normal eqs', 'X\d', ...
         'xcorr/sx2', 'ls_channel'};

Hs = [h_pinv h_ne h_bs h_xc h_ls];

disp('--- Q33 ---');
fprintf('Time to build X = %.4f s\n', t_build);

for i = 1:5
    fprintf('%-12s misalignment = %8.2f dB   total time = %7.3f s\n', ...
        names{i}, mis_db(h_true, Hs(:,i)), T_total(i));
end

fprintf('Theory for xcorr estimate: 10log10(N/M) = %.2f dB\n', ...
    10*log10(N/M));

figure('Name', 'Q33');

stem(t_ms, h_true-h_xc, 'r', 'MarkerSize', 2);
hold on;
stem(t_ms, h_true-h_ls, 'b', 'MarkerSize', 2);
grid on;
xlabel('time (ms)');
ylabel('error');
legend('xcorr/\sigma_x^2', 'least squares');
title('Q33: estimation error');

fprintf('end of q33  \n');
%% Q34

ratios = [1.01 1.02 1.05 1.1 1.25 1.5 2 3 4 6 8 12 16 24 32];
nT = 10;

avg_db = @(v) 10*log10(mean(10.^(v/10)));

misM = zeros(size(ratios));

for i = 1:numel(ratios)

    Mi = round(ratios(i)*N);
    tmp = zeros(nT,1);

    for t = 1:nT
        tmp(t) = sim_fir(h_true, Mi, N, sig_x, ENRdB, 0, M);
    end

    misM(i) = avg_db(tmp);
end

Mv = round(ratios*N);

th_simple = -10*log10(ratios) - ENRdB;
th_refined = 10*log10(N./(Mv-N-1)) - ENRdB;

figure('Name', 'Q34a');

semilogx(ratios, misM, 'ko-');
hold on;
semilogx(ratios, th_simple, 'b--');
semilogx(ratios, th_refined, 'r-');

grid on;
xlabel('M/N');
ylabel('misalignment (dB)');
legend('measured', 'N/(M*ENR)', 'N/((M-N-1)*ENR)');
title('Q34: misalignment vs training length');


ENRs = 0:10:60;
misE = zeros(size(ENRs));

for i = 1:numel(ENRs)

    tmp = zeros(nT,1);

    for t = 1:nT
        tmp(t) = sim_fir(h_true, M, N, sig_x, ENRs(i), 0, M);
    end

    misE(i) = avg_db(tmp);
end

th_E = 10*log10(N/(M-N-1)) - ENRs;

figure('Name', 'Q34b');

plot(ENRs, misE, 'ko-');
hold on;
plot(ENRs, th_E, 'r-');

grid on;
xlabel('ENR (dB)');
ylabel('misalignment (dB)');
legend('measured', 'theory');
title('Q34: misalignment vs ENR');

disp('--- Q34 --- M/N | measured | theory');
disp([ratios.' misM.' th_refined.']);

disp('ENR | measured | theory');
disp([ENRs.' misE.' th_E.']);

fprintf('end of q34  \n');
%% Q35

ENRlin = 10^(ENRdB/10);

for Mi = [1.5 32] * N

    ertr = zeros(nT,1);
    ernew = zeros(nT,1);

    for t = 1:nT
        [~, ertr(t), ernew(t)] = ...
            sim_fir(h_true, Mi, N, sig_x, ENRdB, 0, M);
    end

    th_tr = 10*log10((ENRlin+1) / (1-N/Mi));

    th_new = 10*log10((ENRlin+1) / ...
        (1+N/(Mi-N-1)));

    fprintf(['--- Q35 --- M = %5.1fN: ' ...
        'ERLE train = %.2f dB (theory %.2f) | ' ...
        'ERLE new = %.2f dB (theory %.2f)\n'], ...
        Mi/N, mean(ertr), th_tr, mean(ernew), th_new);

end

fprintf('end of q35  \n');
%% Q36

xs_tr = x_far(idxA_tr);
xs_te = x_far(idxA_te);

[~,~,xq_tr] = dac_model(xs_tr, P.OSR, P.rec, P.BD, P.GD);
[~,~,xq_te] = dac_model(xs_te, P.OSR, P.rec, P.BD, P.GD);

d_tr = sound_system(xs_tr, hc, [], sigma_v, ...
    OSR, P.rec, P.aa, P.BA, P.BD, P.GA, P.GD);

d_te = sound_system(xs_te, hc, [], sigma_v, ...
    OSR, P.rec, P.aa, P.BA, P.BD, P.GA, P.GD);


xn_wn = sig_x * randn(M,1);

[~,~,xq_wn] = dac_model(xn_wn, P.OSR, P.rec, P.BD, P.GD);

d_wn = sound_system(xn_wn, hc, [], sigma_v, ...
    OSR, P.rec, P.aa, P.BA, P.BD, P.GA, P.GD);
% Remove convolution tail to match reference lengths
d_tr = d_tr(1:length(xq_tr));
d_te = d_te(1:length(xq_te));
d_wn = d_wn(1:length(xq_wn));

assert(length(d_tr) == length(xq_tr), ...
    'Training speech reference and output lengths must match.');

assert(length(d_te) == length(xq_te), ...
    'Testing speech reference and output lengths must match.');

assert(length(d_wn) == length(xq_wn), ...
    'White-noise reference and output lengths must match.');

Xs = toeplitz(xq_tr, [xq_tr(1) zeros(1,N-1)]);

Gs = Xs' * Xs;
Gw = Xw' * Xw;

cond_s = cond(Xs);
cond_w = cond(Xw);

lam = 1e-4 * max(real(eig(Gs)));
assert(lam > 0, 'Regularization parameter must be positive.');

h_s0 = ls_channel(xq_tr, d_tr, N, 0);
h_s1 = ls_channel(xq_tr, d_tr, N, lam);

cands = {hh, h_s0, h_s1};

lab = {'white noise, lambda=0', ...
       'speech, lambda=0', ...
       'speech, lambda=1e-4 lmax'};

cnd = [cond_w, cond_s, cond_s];

fprintf('\n--- Q36 --- lambda = %.3g\n', lam);

for i = 1:3

    e_sp = d_te - filter(cands{i}, 1, xq_te);
    e_wn = d_wn - filter(cands{i}, 1, xq_wn);

    mis = mis_db(h_true, cands{i});

    er_sp = erle_db(d_te, e_sp);
    er_wn = erle_db(d_wn, e_wn);

    fprintf(['%-26s cond=%9.3g  mis=%7.2f dB  ' ...
        'ERLE(speech)=%6.2f dB  ERLE(white)=%6.2f dB\n'], ...
        lab{i}, cnd(i), mis, er_sp, er_wn);

end


%% Q36a: Eigenvalue Spectrum

ew = sort(max(real(eig(Gw))/M,0), 'descend');
es = sort(max(real(eig(Gs))/M,0), 'descend');

figure('Name', 'Q36a');

semilogy(ew, 'b');
hold on;
semilogy(es, 'r');

grid on;
xlabel('index');
ylabel('eigenvalue of X''X/M');
legend('white noise', 'speech');
title('Q36: eigenvalue spectrum');


%% Q36b: Frequency Response Error

figure('Name', 'Q36b');

[Hf, f] = freqz(h_true, 1, 2048, fs);

plot(f, 20*log10(abs(Hf)+eps), 'k', 'LineWidth', 1.5);
hold on;

for i = 1:3

    H_est = freqz(cands{i}, 1, 2048, fs);

    plot(f, 20*log10(abs(Hf-H_est)+eps));

end

grid on;
xlabel('frequency (Hz)');
ylabel('Magnitude (dB)');

legend('|H|', ...
       '|H-H_{white}|', ...
       '|H-H_{speech}|', ...
       '|H-H_{speech,reg}|');

title('Q36: where the error lives');

fprintf('end of q36  \n');
%% Q37 

s_seg = s_near(idxB);

s_seg = s_seg * sqrt(Py / mean(s_seg.^2));

% Match the output length with the near-end speech
d_fit = d(1:length(s_seg));

% Add near-end speech to the microphone signal
d37 = d_fit(:) + s_seg(:);
h37 = ls_channel(xq, d37, N, 0);

mis37 = mis_db(h_true, h37);

ENR37 = 10*log10(Py / (Pv_eff + mean(s_seg.^2)));

th37 = 10*log10(N/(M-N-1)) - ENR37;

fprintf(['--- Q37 --- misalignment = %.2f dB | ' ...
    'theory = %.2f dB | Q32 = %.2f dB\n'], ...
    mis37, th37, mis32);

figure('Name', 'Q37');

stem(t_ms, h_true, 'b', 'MarkerSize', 2);
hold on;
stem(t_ms, h37, 'r', 'MarkerSize', 2);

grid on;
xlabel('time (ms)');
ylabel('amplitude');
legend('h[n]', '\hat{h}[n] (with near-end talker)');

title(sprintf('Q37: misalignment = %.1f dB', mis37));
fprintf('end of q 37  \n');


save_phase('phase4', ...
    'h_true', ...
    'hh', ...
    'mis32', ...
    'ENR_eff', ...
    'h_pinv', ...
    'h_ne', ...
    'h_bs', ...
    'h_xc', ...
    'h_ls', ...
    'h_s0', ...
    'h_s1', ...
    'h37', ...
    'mis37');

save_figures('phase4', 'overwrite', true);