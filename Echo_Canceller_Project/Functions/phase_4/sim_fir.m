function [mis, ertr, ernew] = sim_fir(h, M, N, sx, ENRdB, lambda, Mnew)

    h = h(:);

    % Generate training input
    x = sx * randn(M, 1);

    % Pass input through the true channel
    y = filter(h, 1, x);

    % Calculate noise standard deviation
    sv = sqrt(mean(y.^2) / 10^(ENRdB/10));

    % Add noise
    d = y + sv * randn(M, 1);

    % Estimate channel
    hh = ls_channel(x, d, N, lambda);
    hh = hh(:);

    % Calculate misalignment
    mis = 10 * log10(sum((h - hh).^2) / sum(h.^2));

    % Calculate ERLE on training data
    e_train = d - filter(hh, 1, x);
    ertr = erle_db(d, e_train);

    % Generate new independent testing input
    xn = sx * randn(Mnew, 1);

    % Generate new microphone signal using same noise level
    dn = filter(h, 1, xn) + sv * randn(Mnew, 1);

    % Calculate ERLE on new data
    e_new = dn - filter(hh, 1, xn);
    ernew = erle_db(dn, e_new);

end