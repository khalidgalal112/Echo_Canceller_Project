function [f, E] = cumulative_energy(x, fs)  % calculate the cumulative energy for signal
    N = length(x);
    P = abs(fft(x)).^2;
    total = sum(P);  % The total energy
    h = floor(N/2)+1;  % get the part from 0 Hz to Fs/2
    f = (0:h-1)'*fs/N;  % output the frequency axis (Hz) as column
    P = P(1:h);  % overwrite the old one as we stored the total energy in total 
    weight = 2*ones(h, 1); % every positive bin counts twice (mirror the bins to take in consider -ve part)
    weight(1) = 1;  % DC has no mirror
    if mod(N, 2) == 0
        weight(end) = 1;  % at fs/2 has no mirror
    end
    E = cumsum(weight.*P) / total;  % cumulative fraction
end
