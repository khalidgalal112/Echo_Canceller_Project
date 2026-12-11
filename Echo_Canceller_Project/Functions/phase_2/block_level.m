function lev = block_level(d, D)
    nb = length(d)/D;
    lev = zeros(nb, 1);
    for k = 1:nb
        blk = d((k-1)*D+1 : k*D);
        lev(k) = 10*log10(mean(blk.^2) + eps);  % level of one 100 ms frame in dB
    end
end