function [d,echo,xq] = run_chain(x,hc,P,beta,sigma_v)
    x = x(:);
    [xc,~,xq] = dac_model(x,P.OSR,P.rec,P.BD,P.GD);

    if beta > 0
        xc = tanh(beta*xc)/beta;
    end

    mc = filter(hc,1,xc);
    echo = adc_model(mc,P.OSR,P.aa,P.BA,P.GA);

    if sigma_v > 0
        mc = mc + sigma_v*randn(size(mc));
    end
    d = adc_model(mc,P.OSR,P.aa,P.BA,P.GA);
end
