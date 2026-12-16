
function h = measure_channel_agc(x, hc, OSR, rec, aa, GD, GA)
    % Use the actual converter models with quantisation disabled.
    xc = dac_model(x, OSR, rec, Inf, GD);
    mc = conv(xc, hc);
    h = adc_model(mc, OSR, aa, Inf, GA);
end