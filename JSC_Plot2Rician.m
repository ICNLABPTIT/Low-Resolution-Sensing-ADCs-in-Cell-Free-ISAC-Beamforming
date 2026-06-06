function cellfree_2AP_5UE_ISAC_2targets_3schemes()
clear; clc; close all;
cvx_path = 'D:\ProgramExtend\cvx-w64\cvx';
addpath(genpath(cvx_path));
addpath(genpath('./'));


%% ================= PARAMETERS =================
M = 2; 
N_tx_AP = 16;
Nt_tot = M * N_tx_AP;
U = 5;

Karray  = [0 1 2 3 4 6 8 10];
Npoints = length(Karray);

noise_var_comm = 1e-6;
sigma_comm     = sqrt(noise_var_comm);

params.repetitions = 100;
params.geo.line_length = 100;
params.geo.UE_y = 50;
params.geo.target_y = 50;

params.sigmasq_radar_rcs      = 0.1;
params.sigmasq_ue = 1;
params.P = 1;
phiADC   = 0.9885;
alphaPathLoss = 3;

gamma_low  = 0.001;
gamma_high = 50;
gamma_tol  = 1e-3;

rho_comm = 0.9;
P_comm   = rho_comm * params.P;
P_sens   = (1 - rho_comm)*params.P;

N_T       = 2;   % T = 1,2
N_schemes = 3;   % NS, CB, JSC

%% ================= STORAGE =================
SNR_Theory_ADC_sum       = zeros(Npoints, N_schemes, N_T);
SINR_Theory_mean_avg = zeros(Npoints, N_schemes, N_T);

fprintf('\n=== Running simulation (NS, CB, JSC) ===\n');

%% ================= MAIN LOOP =================
for Tvalue = 1:N_T
    T = Tvalue;

    % Initialize accumulators for the current Target configuration
    SNR_Theory_ADC_sum = zeros(Npoints, N_schemes);
    SINR_Theory_sum    = zeros(Npoints, N_schemes);

    for rep = 1:params.repetitions
        fprintf('\n--- Repetition %d/%d for T=%d ---\n', rep, params.repetitions, T);

        min_dist = 10;
        max_dist = min_dist + 2;

        [user_pos, AP_pos, target_pos] = generate_positions( ...
            T, U, M, ...
            params.geo.line_length, ...
            params.geo.target_y, ...
            params.geo.UE_y, ...
            min_dist, max_dist);

        %% ===== FIXED SENSING GEOMETRY =====
        [sensing_angle, ~] = compute_angle_dist(AP_pos, target_pos);
        sensing_beamsteering = beamsteering(sensing_angle.', N_tx_AP);

        F_sensing_CB_norm = sensing_beamsteering * sqrt(1/N_tx_AP);
        F_sensing_CB = F_sensing_CB_norm * sqrt(P_sens);

        current_rng_state = rng; 

        for idx = 1:Npoints
            Kvalue = Karray(idx);
            
            rng(current_rng_state); 

            %% ===== CHANNEL =====
            H_comm = Rician_channel(AP_pos, user_pos, N_tx_AP, Kvalue, alphaPathLoss);

            %% ===== SENSING BEAM =====
            % Null space depends on H_comm, so it updates per K
            F_sensing_NS_norm = beam_nulling(H_comm, sensing_beamsteering);
            F_sensing_NS = F_sensing_NS_norm * sqrt(P_sens);

            %% ================= NS+OPT =================
            wrapped_NS = @(gamma) opt_comm_SOCP_vec( ...
                H_comm, sigma_comm, ...
                P_comm, F_sensing_NS, gamma);

            [F_star_NS, SINR_min_NS] = bisection_SINR( ...
                gamma_low, gamma_high, gamma_tol, wrapped_NS);

            %% ================= CB+OPT =================
            wrapped_CB = @(gamma) opt_comm_SOCP_vec( ...
                H_comm, sigma_comm,  ...
                P_comm, F_sensing_CB, gamma);

            [F_star_CB, ~] = bisection_SINR( ...
                gamma_low, gamma_high, gamma_tol, wrapped_CB);

            %% ================= JSC =================
            sens_streams = 1;
            
            SINR_best = 0; SINR_low = 0; SINR_high = SINR_min_NS; SINR_mid = SINR_min_NS; ok = 0;

            [Q, feasible, SSNR] = opt_jsc_SDP_multiple_Pcom( ...
				    H_comm, sigma_comm, ...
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
				        H_comm, sigma_comm, ...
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


            W_all = {F_star_NS, F_star_CB, F_comm_JSC};
            f_all = {F_sensing_NS, F_sensing_CB, F_sens_JSC};
            
            SNRtemp = zeros(N_schemes);
            SINRtemp = zeros(N_schemes);

            for sch = 1:N_schemes
                SNRtemp(sch) = compute_sensing_SNR_multiple_ADC_theory( ...
                        params.sigmasq_radar_rcs, ...
                        sensing_beamsteering, ...
                        W_all{sch}, ...
                        f_all{sch}, ...
                        phiADC);
                SNR_Theory_ADC_sum(idx, sch) = SNR_Theory_ADC_sum(idx, sch) + SNRtemp(sch);
                    

                % ---- SINR ----
                SINR_th_vec = compute_SINR( ...
                    H_comm, ...
                    W_all{sch}, ...
                    f_all{sch}, ...
                    noise_var_comm);
                SINRtemp(sch) = mean(SINR_th_vec);
                SINR_Theory_sum(idx, sch) = SINR_Theory_sum(idx, sch) + SINRtemp(sch);
            end

            %fprintf('K=%g | SINR -> NS:%.2f | CB:%.2f | JSC:%.2f \n', Karray(idx), ...
            %SINRtemp(1), SINRtemp(2), SINRtemp(3));
            %fprintf('K=%g | SNR  -> NS:%.2f | CB:%.2f | JSC:%.2f \n', Karray(idx), ...
            %SNRtemp(1), SNRtemp(2), SNRtemp(3));
        end 
    end 


    SNR_Theory_ADC_avg(:,:,Tvalue)   = SNR_Theory_ADC_sum / params.repetitions;
    SINR_Theory_mean_avg(:,:,Tvalue) = SINR_Theory_sum / params.repetitions;
    

    fprintf('\n=== Results for T=%d ===\n', T);
    for idx = 1:Npoints
        fprintf('K=%g | SINR -> NS:%.2f | CB:%.2f | JSC:%.2f \n', Karray(idx), ...
            SINR_Theory_mean_avg(idx,1,Tvalue), ...
            SINR_Theory_mean_avg(idx,2,Tvalue), ...
            SINR_Theory_mean_avg(idx,3,Tvalue));
        fprintf('K=%g | SNR  -> NS:%.2f | CB:%.2f | JSC:%.2f \n', Karray(idx), ...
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
        plot(Karray, squeeze(SINR_Theory_mean_avg(:,sch,Tvalue)), ...
            'LineStyle', styles{Tvalue}, ...
            'Marker', markers{sch}, ...
            'Color', colors{sch}, ...
            'LineWidth',1.5, ...
            'MarkerSize',6);
    end
end

xlabel('K');
ylabel('Mean SINR');
title('Mean SINR vs K');

legend('NS T=1','NS T=2', ...
       'CB T=1','CB T=2', ...
       'JSC T=1','JSC T=2', ...
       'Location','best');

box on;




figure; hold on; grid on;

for sch = 1:N_schemes
    for Tvalue = 1:2
        plot(Karray, squeeze(SNR_Theory_ADC_avg(:,sch,Tvalue)), ...
            'LineStyle', styles{Tvalue}, ...
            'Marker', markers{sch}, ...
            'Color', colors{sch}, ...
            'LineWidth',1.5, ...
            'MarkerSize',6);
    end
end

xlabel('K');
ylabel('Sensing SNR');
title('Sensing SNR vs K');

legend('NS T=1','NS T=2', ...
       'CB T=1','CB T=2', ...
       'JSC T=1','JSC T=2', ...
       'Location','best');

box on;