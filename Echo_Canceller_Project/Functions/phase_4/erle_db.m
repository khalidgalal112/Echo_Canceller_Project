function r = erle_db(d, e)
    d = d(:);
    e = e(:);

    r = 10*log10(mean(d.^2) / mean(e.^2));
end