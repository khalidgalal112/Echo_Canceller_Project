function F0 = f0_harmonics(f, mag, mindist)  % F0 = typical gap between harmonic peaks
    ok = f >= 60 & f <= 1500;   % look only between 60 and 1500 Hz
    [~, loc] = findpeaks(mag(ok), f(ok), 'MinPeakProminence', 10, 'MinPeakDistance', mindist);  % peaks >= 10 dB high and >= mindist Hz apart; loc = their Hz
    if numel(loc) < 2  % need at least 2 peaks to get a gap
        F0 = NaN;
        warning('f0_harmonics: fewer than 2 peaks found; adjust prominence/distance.');
    else
        F0 = median(diff(loc));  % gaps between neighbouring peaks, take the median
    end
end
