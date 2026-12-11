function d = howl_sim(g, sigma, hc, scfull, sos, OSR, BD, BA, GD, GA, D, nb)
    xall = zeros((nb+1)*D, 1);  % block 0 = silence before the call
    dall = zeros((nb+1)*D, 1);
    for k = 1:nb
        i1 = k*D+1;  i2 = (k+1)*D;  % samples of block k
        if k > 1
            xall(i1:i2) = max(min(g*dall((k-1)*D+1:k*D), 1), -1);   % x = g d[n-D], clipped
        end
        xwin = xall((k-1)*D+1:(k+1)*D);  % blocks k-1 and k
        xc = dac_model(xwin, OSR, sos, BD, GD);
        mc = fftfilt(hc, xc);  % room
        f1 = (k-1)*D*OSR+1;  f2 = (k+1)*D*OSR;
        mc = mc + scfull(f1:f2) + sigma*randn(2*D*OSR, 1);  % talker + noise
        dwin = adc_model(mc, OSR, sos, BA, GA);
        dall(i1:i2) = dwin(D+1:2*D);  % second half = block k of d
    end
    d = dall(D+1:end);  % remove block 0
end
