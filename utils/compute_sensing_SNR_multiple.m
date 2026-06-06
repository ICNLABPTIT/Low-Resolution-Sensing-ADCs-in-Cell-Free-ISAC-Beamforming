
function sensing_SNR = compute_sensing_SNR_multiple(sigmasq_radar_rcs, sensing_beamsteering, F_comm, F_sensing)
    % Inputs:
    %   sensing_beamsteering : (T x M x N)
    %   F_comm               : (U x M x N)
    %   F_sensing            : (Q x M x N)
    %
    % Computes sum over all targets, streams, and APs of |a_{t,m}^H f_{s,m}|^2,
    % then scales by sigmasq_radar_rcs.

    if isempty(F_comm),    F_comm = zeros(0, size(sensing_beamsteering,2), size(sensing_beamsteering,3)); end
    if isempty(F_sensing), F_sensing = zeros(0, size(sensing_beamsteering,2), size(sensing_beamsteering,3)); end

    stacked_beams_streams = cat(1, F_comm, F_sensing);   % (S x M x N)
    [S, M, N] = size(stacked_beams_streams);
    [T, M2, N2] = size(sensing_beamsteering);
    
    assert(M == M2 && N == N2, 'M/N mismatch between beams and steering.');

    % Reshape to enable implicit expansion:
    %   F4: (1 x S x M x N)
    %   A4: (T x 1 x M x N)
    F4 = reshape(stacked_beams_streams, [1, S, M, N]);
    A4 = reshape(sensing_beamsteering,  [T, 1, M, N]);

    % For each target t, stream s, AP m:
    %   gain(t,s,m) = sum_n  conj(a(t,m,n)) * f(s,m,n)
    % (Note: your original used a.*conj(f); either is fine up to a conjugate.)
    gain = sum(F4 .* conj(A4), 4);         % (T x S x M), summed over N
    per_beam_per_ap_gain = abs(gain).^2;   % (T x S x M)

    sensing_tx_gain = sum(per_beam_per_ap_gain, 'all');   % scalar
    sensing_SNR = sensing_tx_gain * sigmasq_radar_rcs / T;    % scale
end
