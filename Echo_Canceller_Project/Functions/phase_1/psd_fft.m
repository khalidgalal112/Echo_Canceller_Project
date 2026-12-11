function [f, P] = psd_fft(x, Fa)  % one-sided power spectral density by FFT
    N = length(x);
    P = abs(fft(x)).^2/(Fa*N);  % power per Hz of every bin
    h = floor(N/2)+1;  % keep 0 to Fa/2 only
    P = P(1:h);
    P(2:end-1) = 2*P(2:end-1);  % double bins that have a mirror (not DC, not Fa/2)
    f = (0:h-1)'*Fa/N;  % frequency of each bin (Hz)
end