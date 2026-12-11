function y = my_interpolation(x, L)  % ideal (sinc) interpolation of the whole recording by the integer L, one phase r at a time
    N = length(x);
    M = (N-1)*L+1;
    y = zeros(M, 1);  % output vector
    nfft = 2^nextpow2(3*N-2);  % FFT size big enough for a linear convolution
    X = fft(x, nfft);
    k = (-(N-1):(N-1))';  % sample offsets of the sinc
    for r = 0:L-1  % phase r: new points r/L of a sample after each original one
        d = k+r/L;  % distance from the new point to each original sample
        h = ones(size(d));  % sinc(0) = 1
        idx = abs(d) > 1e-12;  % avoid 0/0
        h(idx) = sin(pi*d(idx))./(pi*d(idx));  % sinc
        c = ifft(X.*fft(h, nfft));
        if r == 0  
            q = (0:N-1)';  % phase 0: original sample positions
        else 
            q = (0:N-2)';  % other phases: between samples
        end
        y(q*L+r+1) = real(c(q + N));   % place phase-r values at every L-th fine-grid point
    end
end