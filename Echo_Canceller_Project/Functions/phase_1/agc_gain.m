 function G = agc_gain(w, p)
    K = length(w);
    w_abs = abs(w);
    w_sorted = sort(w_abs);
    i = ceil((1-p)*K);
    a = w_sorted(i);
    G = 1/a;
end