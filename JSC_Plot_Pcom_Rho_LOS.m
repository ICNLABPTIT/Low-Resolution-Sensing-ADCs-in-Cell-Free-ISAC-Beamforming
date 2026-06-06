function cellfree_2AP_5UE_2targets_ISAC_2schemes()
% ============================================================
% 2 AP, 5 UE, 2 Targets (LOS)
% Metrics vs minDistance (avg over repetitions):
%   - Sensing SNR MC: 1-ADC,2-ADC,3-ADC,4-ADC
%   - Sensing SNR Theory
%   - BER (MC)  [log plot]
%   - SINR (MC mean) + SINR (Theory mean)
% Schemes:
%   1) NS+OPT  (SOCP + Nullspace sensing)
%   2) CB+OPT  (SOCP + Conjugate BF sensing)
% ============================================================

cvx_path = 'D:\ProgramExtend\cvx-w64\cvx';
addpath(genpath(cvx_path));
addpath(genpath('./'));
clear; clc; close all;

%% System parameters
M        = 2;
N_tx_AP  = 16;
Nt_tot   = M * N_tx_AP;
U        = 5;
T        = 2;                 % 2 targets

P_comm_ratio = [0.1, 0.25, 0.5, 0.75, 0.9, 0.99];
Npoints = length(P_comm_ratio);
min_dist = 1;
max_dist = 50;   

noise_var_comm = 1;
sigma_comm     = sqrt(noise_var_comm);

params.repetitions = 300;
params.geo.line_length = 100;
params.geo.UE_y = 50;
params.geo.target_y = 50;
params.sigmasq_radar_rcs      = 0.1;
params.sigmasq_radar_receiver = 1;
params.sigmasq_ue = 1;
params.P = 1; %1 fpr each AP
phiADC   = 0.9885;

gamma_low  = 0.01;
gamma_high = 50;
gamma_tol  = 1e-2;



%% Metrics
N_T       = 2;
N_schemes = 3;
names = {'NS+OPT', 'CB+OPT', 'JSC'};

SNR_Theory_ADC_sum       = zeros(Npoints, N_schemes, N_T);
SINR_Theory_mean_avg = zeros(Npoints, N_schemes, N_T);



%% Loop over minDistance points
for Tvalue = 1:N_T
    T = Tvalue;

    for idx = 1:Npoints
        fprintf('idx = %d, %d\n', idx, P_comm_ratio(idx));
        rho_comm = P_comm_ratio(idx);
        P_comm   = rho_comm ;
        P_sens   = (1 - rho_comm);
         

        SNR_Theory_ADC_sum  = zeros(N_schemes,1);
        SINR_Theory_sum = zeros(N_schemes,1);

        for rep = 1:params.repetitions

            %% ===== GEOMETRY =====
            [user_pos, AP_pos, target_pos] = generate_positions( ...
                T, U, M, ...
                params.geo.line_length, ...
                params.geo.target_y, ...
                params.geo.UE_y, ...
                min_dist, max_dist);

            %% ===== CHANNEL =====
            H_comm = LOS_channel(AP_pos, user_pos, N_tx_AP);

            %% ===== SENSING BEAM =====
            [sensing_angle, ~] = compute_angle_dist(AP_pos, target_pos);
            sensing_beamsteering = beamsteering(sensing_angle.', N_tx_AP);

            F_sensing_CB_norm = sensing_beamsteering * sqrt(1/N_tx_AP);
            F_sensing_NS_norm = beam_nulling(H_comm, sensing_beamsteering);

            %% ================= NS+OPT =================
            F_sensing_NS = F_sensing_NS_norm * sqrt(P_sens);

            wrapped_NS = @(gamma) opt_comm_SOCP_vec( ...
                H_comm, sigma_comm, P_comm, F_sensing_NS, gamma);

            [F_star_NS, SINR_min_NS] = bisection_SINR( ...
                gamma_low, gamma_high, gamma_tol, wrapped_NS);

            %% ================= CB+OPT =================
            F_sensing_CB = F_sensing_CB_norm * sqrt(P_sens);

            wrapped_CB = @(gamma) opt_comm_SOCP_vec( ...
                H_comm, sigma_comm, P_comm, F_sensing_CB, gamma);

            [F_star_CB, ~] = bisection_SINR( ...
                gamma_low, gamma_high, gamma_tol, wrapped_CB);

            %% ================= JSC =================
			sens_streams = 1;           
            SINR_best = 0; SINR_low = 0; SINR_high = SINR_min_NS; SINR_mid = SINR_min_NS; ok = 0;

            [Q, feasible, SSNR] = opt_jsc_SDP_multiple_Pcom( ...
				    H_comm, params.sigmasq_ue, ...
				    SINR_mid, ...
				    sensing_beamsteering, sens_streams, ...
				    params.sigmasq_radar_rcs, ...
				    params.P, P_sens);
            if feasible
                    ok = 1;
                    Q_best = Q;
            end
                        
            if(ok == 0)
                for step = 1:10
                    SINR_mid = (SINR_low + SINR_high)/2;
            
                    [Q, feasible, SSNR] = opt_jsc_SDP_multiple_Pcom( ...
				        H_comm, params.sigmasq_ue, ...
				        SINR_mid, ...
				        sensing_beamsteering, sens_streams, ...
				        params.sigmasq_radar_rcs, ...
				        params.P, P_sens);
            
                    if feasible
                        SINR_low = SINR_mid;
                        Q_best = Q;
                        SINR_best = SINR_mid;
                    else
                        SINR_high = SINR_mid;
                    end
                    %fprintf('Value=%.2f, SNR=%.2f\n', SINR_mid, SSNR);
                end
            end

			[F_comm_JSC, F_sens_JSC] = SDP_beam_extraction(Q_best, H_comm);


            %% ===== PACK =====
            W_all = {F_star_NS, F_star_CB, F_comm_JSC};
            f_all = {F_sensing_NS, F_sensing_CB, F_sens_JSC};

            %% ===== METRICS =====
            for sch = 1:N_schemes
                SNR_Theory_ADC_sum(sch) = SNR_Theory_ADC_sum(sch) + ...
                    compute_sensing_SNR_multiple_ADC_theory( ...
                        params.sigmasq_radar_rcs, ...
                        sensing_beamsteering, ...
                        W_all{sch}, ...
                        f_all{sch}, phiADC);
                %compute_sensing_SNR_multiple_ADC_theory metric_struct.SSNR = compute_sensing_SNR(sigmasq_radar_rcs, sensing_beamsteering, F_comm, F_sensing, phiADC);

                % ---- SINR ----
                SINR_th_vec = compute_SINR( ...
                    H_comm, ...
                    W_all{sch}, ...
                    f_all{sch}, ...
                    noise_var_comm);

                SINR_Theory_sum(sch) = ...
                    SINR_Theory_sum(sch) + mean(SINR_th_vec(:));
            end
        end

        %% ===== AVERAGE =====
        SNR_Theory_ADC_avg(idx,:,Tvalue) = ...
            (SNR_Theory_ADC_sum / params.repetitions).';

        SINR_Theory_mean_avg(idx,:,Tvalue) = ...
            (SINR_Theory_sum / params.repetitions).';
        
        fprintf('T=%d SINR | NS=%.2f | CB=%.2f | JSC=%.2f \n', T, ...
            SINR_Theory_mean_avg(idx,1,Tvalue), ...
            SINR_Theory_mean_avg(idx,2,Tvalue), ...
            SINR_Theory_mean_avg(idx,3,Tvalue));
        fprintf('T=%d SNR | NS=%.2f | CB=%.2f | JSC=%.2f \n', T, ...
            SNR_Theory_ADC_avg(idx,1,Tvalue), ...
            SNR_Theory_ADC_avg(idx,2,Tvalue), ...
            SNR_Theory_ADC_avg(idx,3,Tvalue));
    end
end


set_default_plot;
styles  = {'-','-.',':'};   
markers = {'o', 's', 'x'};
colors = {
[0.0000 0.4470 0.7410],
[0.8500 0.3250 0.0980],
[0.9290 0.6940 0.1250],
[0.4940 0.1840 0.5560],
[0.6350 0.0780 0.1840],
[0.4660 0.6740 0.1880],
[0.3010 0.7450 0.9330]
}; 

figure; hold on; grid on;

for sch = 1:N_schemes
    for Tvalue = 1:2
        plot(P_comm_ratio, squeeze(SINR_Theory_mean_avg(:,sch,Tvalue)), ...
            'LineStyle', styles{Tvalue}, ...
            'Marker', markers{sch}, ...
            'Color', colors{sch}, ...
            'LineWidth',1.5, ...
            'MarkerSize',6);
    end
end

xlabel('Communication Power ratio (\rho)');
ylabel('Mean SINR');
%title('Mean SINR vs dmin');
legend('NS T=1','NS T=2', ...
       'CB T=1','CB T=2', ...
       'JSC T=1','JSC T=2', ...
       'Location','best');
box on;




figure; hold on; grid on;

for sch = 1:N_schemes
    for Tvalue = 1:2
        plot(P_comm_ratio, squeeze(SNR_Theory_ADC_avg(:,sch,Tvalue)), ...
            'LineStyle', styles{Tvalue}, ...
            'Marker', markers{sch}, ...
            'Color', colors{sch}, ...
            'LineWidth',1.5, ...
            'MarkerSize',6);
    end
end

xlabel('Communication Power ratio (\rho)');
ylabel('Sensing SNR');
%title('Sensing SNR vs dmin');
legend('NS T=1','NS T=2', ...
       'CB T=1','CB T=2', ...
       'JSC T=1','JSC T=2', ...
       'Location','best');

box on;