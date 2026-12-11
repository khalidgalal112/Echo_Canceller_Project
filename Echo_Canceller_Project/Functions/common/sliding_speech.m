function [active, tstart] = sliding_speech(x, fr)
    win = round(0.1*fr);  % window of length 100 ms -> 4800 samples
    nwin = floor(length(x)/win);  % number of windows needed
    thr = 0.04*max(abs(x));  % threshold of 4% from the peak
    active = false(nwin,1);  % make a column of nwin zeros (false)
    for k = 1:nwin
        seg = x((k-1)*win+1 : k*win);  % cut out the window we need to test from the signal
        active(k) = sqrt(mean(seg.^2)) > thr;  % test if RMS is above threshold so there is speech (true)
    end
    tstart = ((0:nwin-1)'*win)/fr;  % start time of each window (sec)
end