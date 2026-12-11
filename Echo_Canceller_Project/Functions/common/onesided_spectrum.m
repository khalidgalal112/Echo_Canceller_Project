function [f, mag_dB] = onesided_spectrum(x, fs, nfft)  % get the frequency axis and the magnitude in dB
    N = length(x);
    if nargin < 3, nfft = N; end  % if there is no third input -> same as Q3 (no padding)
    Y = fft(x, nfft)/N;  % DFT of signal scaled by N
    k = floor(nfft/2);  % points from 0 to fr/2
    f = (0:k)'*fs/nfft;  % frequency axis in Hz
    mag = abs(Y(1:k+1));  % magnitude of each bin
    if mod(nfft, 2) == 0  % even nfft -> last bin has no mirror
        mag(2:end-1) = 2*mag(2:end-1);  % double all except DC and the last bin
    else   % odd nfft -> last bin has a mirror
        mag(2:end) = 2*mag(2:end);  % double all except DC
    end
    mag_dB = 20*log10(mag + eps);  % convert it to dB, eps to avoids log10(0) = -Inf
end