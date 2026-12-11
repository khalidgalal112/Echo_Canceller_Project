function r = alias_ratio(x, fs, Fa)
    N = length(x);
    P = abs(fft(x)).^2;  % energy of every frequency bin
    h = floor(N/2) + 1;  % keep 0 to Fa/2 only
    P = P(1:h);
    f = (0:h-1)'*Fa/N;  % frequency of each bin (Hz)
    above = sum(P(f > fs/2));  % energy above fs/2
    below = sum(P(f <= fs/2));  % energy below fs/2
    r = 10*log10(above/below);  % ratio in dB
end