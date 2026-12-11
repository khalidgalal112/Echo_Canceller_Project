function [sos, n] = design_lowpass(type, fp, fst, Fa)
    Rp = 1;  Rs = 40;  % specification (4)
    Wp = fp/(Fa/2);  Ws = fst/(Fa/2);  % edges as fractions (not Hz) of Fa/2 (MATLAB wants this)
    if strcmp(type, 'butter')
        [n, Wn] = buttord(Wp, Ws, Rp, Rs);  % smallest order + cut-off to use
        [z, p, k] = butter(n, Wn);  % zeros, poles, gain
    else
        [n, Wn] = ellipord(Wp, Ws, Rp, Rs);  % smallest order + cut-off to use
        [z, p, k] = ellip(n, Rp, Rs, Wn);  % zeros, poles, gain 
    end
    sos = zp2sos(z, p, k);  % second-order sections (sos)
end
