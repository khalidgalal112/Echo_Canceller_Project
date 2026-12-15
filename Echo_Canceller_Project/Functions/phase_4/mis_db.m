function m = mis_db(h, hh)
    h = h(:);
    hh = hh(:);

    m = 10*log10(sum((h - hh).^2) / sum(h.^2));
end