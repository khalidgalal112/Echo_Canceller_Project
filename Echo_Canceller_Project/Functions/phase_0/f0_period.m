function F0 = f0_period(x, fs)  % finds the pitch period T0 and returns F0 = 1/T0
    x = x(:)-mean(x);  % column & remove the average (DC)
    N = length(x);  
    lo = round(fs/400);  % shortest period tried (F0 = 400 Hz)
    hi = round(fs/70);  % longest period tried (F0 = 70 Hz)
    r = zeros(hi-lo+1, 1);  % score of every shift from lo to hi
    for lag = lo:hi % trying each shift
        a = x(1:N-lag);  % original wave 
        b = x(1+lag:N);  % same wave shifted by lag samples
        r(lag-lo+1) = sum(a.*b) / sqrt(sum(a.^2)*sum(b.^2));   % normalised match (1 = identical)
    end
    [pk, loc] = findpeaks(r);  % local maxima of the score curve
    if isempty(pk)   % no peak found -> take the best score
        [~, loc] = max(r);
    else
        loc = loc(find(pk >= 0.9*max(pk), 1));   % first strong peak -> T0, not 2*T0
    end
    F0 = fs / (loc + lo - 1);   % index -> shift in samples, then F0 = fs/shift
end
