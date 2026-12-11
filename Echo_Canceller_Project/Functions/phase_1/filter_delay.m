function tau = filter_delay(sos, f0, Fa)  % group delay of an sos filter at f0 (s)
    df = 1;  % small step around f0 (Hz)
    H = freqz(sos, [f0-df, f0+df], Fa);  % response at f0-1 Hz and f0+1 Hz
    dphi = angle(H(2)/H(1));  % phase change between the two points (rad)
    tau = -dphi/(2*pi*2*df);  % delay = -(phase change)/(frequency change in rad/s)
end