 function d = adc_model(mc, OSR, aa, B, G)
    % Anti-Aliasing Filter
    if isempty(aa)
        mf = mc;
    else
        mf = sosfilt(aa, mc);
    end
    % Sampling
    ds = mf(1:OSR:end);
    % Quantization
    if isinf(B)
        d = ds;
    else
        q = 2 / (2^B);
        d_temp = G * ds;
        % Rounding
        d_temp = q * round(d_temp / q);
        % Clipping
        d_temp = min(max(d_temp, -1), 1-q);
        % Remove Gain
        d = d_temp / G;
    end
end