
function d = sound_system(x, hc, sc, sigma_v, OSR, rec, aa, BA, BD, GA, GD)
    xc = dac_model(x, OSR, rec, BD, GD);
    mc = conv(xc, hc);

    if ~isempty(sc)
        mc(1:length(sc)) = mc(1:length(sc)) + sc(:);
    end

    mc = mc + sigma_v*randn(size(mc));
    d = adc_model(mc, OSR, aa, BA, GA);
end