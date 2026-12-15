function d = sound_system(x, hc, s_near, sigma_v, P)
%SOUND_SYSTEM Simulates the complete acoustic/electronic system.
%
% Inputs:
%   x       : Far-end input signal at sampling frequency fs
%   hc      : Room impulse response at fine-grid sampling rate
%   s_near  : Near-end speech at ADC sampling rate (use [] if absent)
%   sigma_v : Standard deviation of microphone noise at fine-grid rate
%   P       : System parameters structure
%
% Output:
%   d       : Microphone output at ADC sampling rate

    % Make input signals column vectors
    x = x(:);
    hc = hc(:);

    % 1) DAC: convert far-end signal to fine-grid signal
    [xc, ~, ~] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);

    % 2) Room channel: pass signal through room impulse response
    mc = filter(hc, 1, xc);

    % 3) Add microphone noise at fine-grid sampling rate
    if sigma_v > 0
        mc = mc + sigma_v * randn(size(mc));
    end

    % 4) ADC: anti-alias filtering, sampling, and quantization
    d = adc_model(mc, P.OSR, P.aa, P.BA, P.GA);

    % 5) Add near-end speech at ADC output, if provided
    if ~isempty(s_near)
        s_near = s_near(:);

        assert(length(s_near) == length(d), ...
            'Near-end speech and ADC output must have the same length.');

        d = d + s_near;
    end

end