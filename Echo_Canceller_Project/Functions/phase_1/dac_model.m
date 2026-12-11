function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
    x = x(:);
    % Quantization
    if isinf(B)
        xq = x;
    else
        q = 2 / (2^B);
        x_temp = G * x;
        % Rounding
        x_temp = q * round(x_temp / q);
        % Clipping
        x_temp = min(max(x_temp, -1), 1-q);
        % Remove Gain
        xq = x_temp / G;
    end
    % Zero-Order Hold
    xs = repelem(xq, OSR);
    % Reconstruction Filter
    if isempty(rec)
        xc = xs;
    else
        xc = sosfilt(rec, xs);
    end
end
