function cellfree_ADC()

clear; clc; close all;

%% System parameters
SNR = 0:0.1:10;   % dải SNR đúng
Npoints = length(SNR);

phi1ADC = 0.6261;
phi2ADC = 0.8796;
phi3ADC = 0.9628;
phi4ADC = 0.9885;
phi0ADC = 1;

% Preallocate
SNR1 = zeros(1, Npoints);

%% Compute
SNR1 = phi1ADC .* SNR ./ (1 + (1 - phi1ADC) .* SNR);
SNR2 = phi2ADC .* SNR ./ (1 + (1 - phi2ADC) .* SNR);
SNR3 = phi3ADC .* SNR ./ (1 + (1 - phi3ADC) .* SNR);
SNR4 = phi4ADC .* SNR ./ (1 + (1 - phi4ADC) .* SNR);

figure;
plot(SNR, SNR1, SNR, SNR2, SNR, SNR3, SNR, SNR4, SNR, SNR, 'LineWidth', 2);
legend( '1-bit ADC','2-bits ADC','3-bits ADC','4-bits ADC', 'No ADC', 'Location','best');
xlabel('Input SNR');
ylabel('Effective SNR after ADC');
title('ADC Impact on SNR');
grid on;

end