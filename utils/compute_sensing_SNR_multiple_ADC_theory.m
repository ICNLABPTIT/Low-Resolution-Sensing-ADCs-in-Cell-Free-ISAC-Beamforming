function sensing_SNR = compute_sensing_SNR_multiple_ADC_theory( ...
    sigmasq_radar_rcs, sensing_beamsteering, ...
    F_comm, F_sensing, phiADC)

    % Inputs:
    %   sensing_beamsteering : (T x M x N)
    %   F_comm               : (U x M x N)
    %   F_sensing            : (Q x M x N)
    %   phiADC               : ADC factor


    stacked_beams_streams = cat(1, F_comm, F_sensing);   % (S x M x N)
    [S, M, N] = size(stacked_beams_streams);
    [T, M2, N2] = size(sensing_beamsteering);

    assert(M == M2 && N == N2, 'M/N mismatch between beams and steering.');

    % ===== Vectorized beamforming gain =====
    F4 = reshape(stacked_beams_streams, [1, S, M, N]);   % (1 x S x M x N)
    A4 = reshape(sensing_beamsteering,  [T, 1, M, N]);   % (T x 1 x M x N)

    gain = sum(F4 .* conj(A4), 4);        % (T x S x M)
    per_beam_per_ap_gain = abs(gain).^2;  % (T x S x M)

    sensing_tx_gain = sum(per_beam_per_ap_gain, 'all') / T;

    % ===== Ideal SNR (no ADC) =====
    sensing_SNR_ideal = sensing_tx_gain * sigmasq_radar_rcs;

    % ===== ADC quantization noise =====
    sumSigmaQ2 = phiADC * (1 - phiADC) * (sensing_SNR_ideal + 1);

    % ===== Final SNR =====
    sensing_SNR = sensing_SNR_ideal / (1 + sumSigmaQ2 / (phiADC^2));

end