function y = echo_mix(x, d, T, attenuation, fs)

    delay_samples = round(T * 1e-3 * fs);

    echo_gain = 10^(-attenuation/20);

    delayed_echo = [zeros(delay_samples,1); d];

    original = [x; zeros(length(d) + delay_samples,1)];

    y = original + echo_gain * [delayed_echo; zeros(length(x),1)];

end