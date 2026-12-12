function d = howl_sim(g, sigma, hc, scfull, sos, OSR, BD, BA, GD, GA, D, nb)

    xall = zeros(nb*D, 1);
    dall = zeros(nb*D, 1);

    % Generate microphone noise for the whole simulation
    noise = sigma * randn(nb*D*OSR, 1);

    for k = 1:nb

        i1 = (k-1)*D + 1;
        i2 = k*D;

        % Feedback from the previous block
        
        if k > 1
            xall(i1:i2) = max(min(g*dall(i1-D:i2-D), 1), -1);
        end

        % Process the complete signal up to the current block
        xcurrent = xall(1:i2);

        xc = dac_model(xcurrent, OSR, sos, BD, GD);
        mc = fftfilt(hc, xc);

        % Add near-end speech and microphone noise
        mc = mc + scfull(1:i2*OSR) + noise(1:i2*OSR);

        dcurrent = adc_model(mc, OSR, sos, BA, GA);

        % Keep only the current block
        dall(i1:i2) = dcurrent(i1:i2);

    end

    d = dall;

end