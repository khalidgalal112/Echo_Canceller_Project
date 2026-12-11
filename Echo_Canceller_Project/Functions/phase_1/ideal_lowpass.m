function y = ideal_lowpass(x, fc, fs)  % brick-wall low-pass by zeroing the DFT above fp
    N = length(x);
    X = fft(x);  % DFT of the whole excerpt
    kc = floor(fc*N/fs);  % last bin to keep (fp)
    X(kc+2:N-kc) = 0;
    y = real(ifft(X));

end
