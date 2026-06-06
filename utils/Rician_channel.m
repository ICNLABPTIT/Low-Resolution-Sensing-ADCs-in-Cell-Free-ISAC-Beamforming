function [H] = Rician_channel(x_pos, y_pos, x_ant, K, alpha)

    %% Geometry
    [angle, dist] = compute_angle_dist(x_pos, y_pos);

    % Match AP-user dimension
    dist = dist.';

    %% LOS component
    H_LOS = beamsteering(angle.', x_ant);

    %% NLOS component
    H_NLOS = (randn(size(H_LOS)) + 1j*randn(size(H_LOS))) / sqrt(2);

    %% Pathloss
    beta = 1 ./ (1 + (dist).^alpha); % beta = 1 ./ (1 + (dist/10).^alpha);

    % Expand beta to M x U x Nt
    beta = repmat(beta, [1 1 size(H_LOS,3)]);

    %% Rician channel
    H = sqrt(beta) .* ...
        ( sqrt(K/(K+1)) .* H_LOS + ...
          sqrt(1/(K+1)) .* H_NLOS );

end