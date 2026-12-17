clear;
clc;
close all;
rng(5);

thisDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(thisDir);
addpath(projectDir);
paths = setup_paths();

% Load previous phases
S0 = load(fullfile(paths.data, 'phase0_results.mat'), 'ac', 'sc');
S1 = load(fullfile(paths.data, 'phase1_results.mat'), 'P');
S2 = load(fullfile(paths.data, 'phase2_results.mat'), ...
    'hc', 'factor', 'Fa', 'fs', 'OSR', 'rec', 'aa', 'BA', 'BD', 'GA', 'GD');
S3 = load(fullfile(paths.data, 'phase3_results.mat'), 'sigma_v');

P = S1.P;
P.GA = S2.GA;
P.GD = S2.GD;

fs = S2.fs;
Fa = S2.Fa;
OSR = S2.OSR;
sigma_v = S3.sigma_v;
hcA = S2.hc(:);
N = 1024;

ac = S0.ac(:);
sc = S0.sc(:);

% Prepare the two speech signals
GF = agc_gain(adc_model(ac, OSR, P.aa, Inf, 1), 0);
x_far = adc_model(ac, OSR, P.aa, P.BA, GF);
s_near = adc_model(sc, OSR, P.aa, Inf, 1);

%% Q38 - Build the 18-second conversation

T = 18;
L = T*fs;
x = zeros(L,1);
near = zeros(L,1);

% First two seconds: training noise
x(1:2*fs) = 0.25*randn(2*fs,1);

% Speech sections
idxA = round(60*fs) + (1:14*fs);
x(2*fs+1:13*fs) = x_far(idxA(1:11*fs));
x(13*fs+1:15*fs) = 0.25*randn(2*fs,1);
x(15*fs+1:18*fs) = x_far(idxA(11*fs+1:14*fs));

% Double talk from 7 to 13 seconds
idxB = round(122*fs) + (1:6*fs);
near(7*fs+1:13*fs) = s_near(idxB);

% Match the near-end level to the echo during the Q39 double-talk interval
[xc_test,~,~] = dac_model(x, OSR, P.rec, P.BD, P.GD);
tmp_echo_fine = filter(hcA,1,xc_test);
tmp_echo_adc = adc_model(tmp_echo_fine, OSR, P.aa, P.BA, P.GA);
iiDT = 7*fs+1:10*fs;
echo_level = sqrt(mean(tmp_echo_adc(iiDT).^2));
tmp_near = near(iiDT);
near_level = sqrt(mean(tmp_near.^2));
near(7*fs+1:13*fs) = near(7*fs+1:13*fs) * echo_level/(near_level+eps);

% Room B: microphone moved at 10 seconds
R = load(fullfile(paths.data,'room_B.txt'));
tauB = R(:,1);
aB = R(:,2);
hcB = accumarray(round(tauB*Fa)+1, aB);
hcB = hcB*S2.factor;

% Simulate the two room sections
[xc,~,xq] = dac_model(x, OSR, P.rec, P.BD, P.GD);
mcA = filter(hcA,1,xc);
mcB = filter(hcB,1,xc);
changeFine = 10*fs*OSR;
mc = mcA;
mc(changeFine+1:end) = mcB(changeFine+1:end);

% ADC output with and without microphone noise
d_echo = adc_model(mc, OSR, P.aa, P.BA, P.GA);
d = adc_model(mc + sigma_v*randn(size(mc)), OSR, P.aa, P.BA, P.GA);
d = d + near;

% Estimate the channel using only the first training burst
Mtrain = 2*fs;
hhat = ls_channel(xq(1:Mtrain), d(1:Mtrain)-near(1:Mtrain), N, 0);

yhat = filter(hhat,1,xq);
e = d-yhat;

% Q38 plot
t = (0:L-1)/fs;
figure('Name','Q38 - Conversation');
subplot(3,1,1);
plot(t,x); grid on; ylabel('x[n]');
subplot(3,1,2);
plot(t,d); grid on; ylabel('d[n]');
subplot(3,1,3);
plot(t,e); grid on; ylabel('e[n]'); xlabel('Time (s)');
sgtitle('Q38 - Echo cancellation');

% Metrics for each part of the conversation
segments = [0 2; 2 7; 7 10; 10 13; 13 15; 15 18];
segmentNames = {'Training 1','Far-end only','Double talk', ...
    'Double talk + room B','Training 2','Far-end only after retraining'};

ERLE_segments = zeros(6,1);
trueAtt_segments = zeros(6,1);

fprintf('\nQ38 - Segment results\n');
for k = 1:6
    ii = floor(segments(k,1)*fs)+1 : floor(segments(k,2)*fs);
    ERLE_segments(k) = 10*log10(mean(d(ii).^2)/(mean(e(ii).^2)+eps));
    trueAtt_segments(k) = 10*log10(mean(d_echo(ii).^2) / ...
        (mean((d_echo(ii)-yhat(ii)).^2)+eps));
    fprintf('%-32s ERLE = %7.2f dB, true echo attenuation = %7.2f dB\n', ...
        segmentNames{k}, ERLE_segments(k), trueAtt_segments(k));
end

%% Q39 - Double talk
ii39 = 7*fs+1:10*fs;
residualEcho39 = d_echo(ii39)-yhat(ii39);
nearRMS39 = sqrt(mean(near(ii39).^2));
residualRMS39 = sqrt(mean(residualEcho39.^2));

fprintf('\nQ39\n');
fprintf('Near-end voice RMS = %.6f\n',nearRMS39);
fprintf('Residual echo RMS = %.6f\n',residualRMS39);
fprintf('Near-end / residual echo = %.2f dB\n', ...
    20*log10((nearRMS39+eps)/(residualRMS39+eps)));

figure('Name','Q39 - Double talk');
plot(t(ii39),near(ii39),'b'); hold on;
plot(t(ii39),residualEcho39,'r');
grid on;
xlabel('Time (s)'); ylabel('Amplitude');
legend('Near-end voice','Residual echo');
title('Q39 - Double talk');

%% Q40 - Room change and retraining
ii40 = 10*fs+1:13*fs;
attenBefore = 10*log10(mean(d_echo(ii40).^2) / ...
    (mean((d_echo(ii40)-yhat(ii40)).^2)+eps));

% Retrain using the second noise burst, now in room B
iiTrain2 = 13*fs+1:15*fs;
hhat2 = ls_channel(xq(iiTrain2), d(iiTrain2)-near(iiTrain2), N, 0);
yhat2 = filter(hhat2,1,xq);
e2 = d-yhat2;

iiAfter = 15*fs+1:18*fs;
attenAfter = 10*log10(mean(d_echo(iiAfter).^2) / ...
    (mean((d_echo(iiAfter)-yhat2(iiAfter)).^2)+eps));

fprintf('\nQ40\n');
fprintf('True echo attenuation after room change, before retraining = %.2f dB\n',attenBefore);
fprintf('True echo attenuation after retraining = %.2f dB\n',attenAfter);

figure('Name','Q40 - Retraining');
plot(t(iiAfter),d_echo(iiAfter)-yhat(iiAfter)); hold on;
plot(t(iiAfter),d_echo(iiAfter)-yhat2(iiAfter));
grid on;
xlabel('Time (s)'); ylabel('Residual echo');
legend('Old estimate','New estimate');
title('Q40 - Before and after retraining');

%% Q41 - Effect of filter length
T60_41 = 0.30;
[tau41,a41] = make_room_local(0.5,T60_41,0.40,5000);
hc41 = room_grid_local(tau41,a41,Fa);

% Set the effective channel level to 6 dB ERL
h41test = measure_channel([1;zeros(199,1)],hc41,OSR,P.rec,P.aa);
hc41 = hc41 * (10^(-6/20)/(norm(h41test)+eps));

Nlist = 128:128:2048;
ERLE_N = zeros(size(Nlist));
M41 = round(1.5*fs);
xtr41 = 0.25*randn(M41,1);
xtest41 = 0.25*randn(2*fs,1);

[dtr41,~,xqtr41] = run_chain(xtr41,hc41,P,0,0);
[dte41,~,xqte41] = run_chain(xtest41,hc41,P,0,0);

for k = 1:length(Nlist)
    hh41 = ls_channel(xqtr41,dtr41,Nlist(k),0);
    y41 = filter(hh41,1,xqte41);
    e41 = dte41-y41;
    ERLE_N(k) = 10*log10(mean(dte41.^2)/(mean(e41.^2)+eps));
end

% Approximation from the exponential energy decay:
% |a_l|^2 decays by 60 dB over T60, so ERLE ~= 60*(N/fs)/T60.
ERLE_approx = 60*(Nlist/fs)/T60_41;

figure('Name','Q41 - Filter length');
plot(Nlist,ERLE_N,'o-'); hold on;
plot(Nlist,ERLE_approx,'--');
grid on;
xlabel('Number of taps N'); ylabel('ERLE (dB)');
legend('Measured','Approximation');
title('Q41 - ERLE versus filter length');

fprintf('\nQ41\n');
for k = 1:length(Nlist)
    fprintf('N = %4d, ERLE = %7.2f dB, approximate = %7.2f dB\n', ...
        Nlist(k),ERLE_N(k),ERLE_approx(k));
end

%% Q42 - Effect of ADC resolution
BA_list = 4:16;
ERLE_BA = zeros(size(BA_list));

xtr42 = 0.25*randn(2*fs,1);
xtest42 = 0.25*randn(2*fs,1);

for k = 1:length(BA_list)
    Pi = P;
    Pi.BA = BA_list(k);

    [dtr42,~,xqtr42] = run_chain(xtr42,hcA,Pi,0,0);
    [dte42,~,xqte42] = run_chain(xtest42,hcA,Pi,0,0);

    hh42 = ls_channel(xqtr42,dtr42,N,0);
    y42 = filter(hh42,1,xqte42);
    e42 = dte42-y42;

    ERLE_BA(k) = 10*log10(mean(dte42.^2)/(mean(e42.^2)+eps));
end

figure('Name','Q42 - ADC resolution');
plot(BA_list,ERLE_BA,'o-');
grid on;
xlabel('ADC resolution BA (bits)'); ylabel('ERLE (dB)');
title('Q42 - ERLE versus ADC resolution');

fprintf('\nQ42\n');
for k = 1:length(BA_list)
    fprintf('BA = %2d bits, ERLE = %.2f dB\n',BA_list(k),ERLE_BA(k));
end
fprintf('Phase 1 ADC resolution = %d bits\n',P.BA);

%% Q43 - Loudspeaker distortion
betaList = [1 3];
levelList = [1 0.1];
ERLE_dist = zeros(length(betaList),length(levelList));

xtr43 = 0.25*randn(2*fs,1);
xtest43 = 0.25*randn(2*fs,1);

for ib = 1:length(betaList)
    for il = 1:length(levelList)
        beta = betaList(ib);
        level = levelList(il);

        [dtr43,~,xqtr43] = run_chain(xtr43*level,hcA,P,beta,0);
        [dte43,~,xqte43] = run_chain(xtest43*level,hcA,P,beta,0);

        hh43 = ls_channel(xqtr43,dtr43,N,0);
        y43 = filter(hh43,1,xqte43);
        e43 = dte43-y43;

        ERLE_dist(ib,il) = 10*log10(mean(dte43.^2)/(mean(e43.^2)+eps));
        fprintf('beta = %d, level = %.1f, ERLE = %.2f dB\n', ...
            beta,level,ERLE_dist(ib,il));
    end
end

figure('Name','Q43 - Loudspeaker distortion');
bar(ERLE_dist);
grid on;
set(gca,'XTickLabel',{'beta = 1','beta = 3'});
legend('Normal level','One tenth level');
ylabel('ERLE (dB)');
title('Q43 - Effect of loudspeaker distortion');

%% Save Phase 5 results
save_phase('phase5','hhat','hhat2','x','d','e','e2', ...
    'ERLE_segments','trueAtt_segments','attenBefore','attenAfter', ...
    'ERLE_N','Nlist','ERLE_BA','BA_list','ERLE_dist','betaList','levelList');
save_figures('phase5','overwrite',true);