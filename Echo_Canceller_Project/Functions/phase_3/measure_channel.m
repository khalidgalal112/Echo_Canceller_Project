function h = measure_channel(x, hc, OSR, rec, aa)
    xs = repelem(x(:), OSR);
    if isempty(rec)
        xc = xs;
    else
        xc = sosfilt(rec, xs);
    end
    mc = conv(xc, hc);
    if isempty(aa)
        mf = mc;
    else
        mf = sosfilt(aa, mc);
    end
    h = mf(1:OSR:end);
end
