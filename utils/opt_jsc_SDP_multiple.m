function [F_star, feasible, SSNR_opt] = opt_jsc_SDP_multiple(H_comm, sigmasq_comm, gamma, sensing_beamsteering, sensing_streams, sigmasq_sens, P_all, p_comm)

    [U, M, N] = size(H_comm);
    H_st = reshape(H_comm, U, []);
    
    D = zeros(M, M*N, M*N);
    for m = 1:M
        diag_idx = (m:M:M*N);
        D(m, diag_idx, diag_idx) = eye(N);
    end

    %a = reshape(sensing_beamsteering, 1, []);
    %A = a'*a;

    SS = reshape(sensing_beamsteering, [], M*N);  % S: (T x MN)
    A = SS' * SS;                              % A_sum: (MN x MN)

    assert(sensing_streams >= 0);
    num_streams = U+sensing_streams;
    sense_idx   = U + 1;
    %%
    cvx_begin sdp quiet

        variable F(M*N, M*N, num_streams) hermitian semidefinite

        obj = 0;
        F_stream_sum = sum(F, 3);
        for m_t = 1:M
            Dmt = squeeze(D(m_t, :, :));
            obj = obj + trace(Dmt*A*Dmt*F_stream_sum);
        end
        obj = obj * sigmasq_sens;

        maximize(obj)
        for u = 1:U
            Q_u = (H_st(u, :)'*H_st(u,:));
            L_u = 0;
            for b = 1:num_streams
                if b ~= u
                    L_u = L_u + trace(Q_u*squeeze(F(:, :, b)));
                end
            end
            % The following expression is hermitian but not recognized by CVX
            % Thus, we need the following real - imag
            % NEW for figure 5 - gamma(u)
            real((1/gamma) * trace(Q_u*squeeze(F(:, :, u))) - L_u) >=  sigmasq_comm; 
            imag((1/gamma) * trace(Q_u*squeeze(F(:, :, u))) - L_u) == 0;
        
        end
        % Power Constraints
        for m_t=1:M
            Dmt = squeeze(D(m_t, :, :));
            trace(Dmt*F_stream_sum) <= P_all;
        end

        % Psensing condition
        for m_t = 1:M
            Dmt = squeeze(D(m_t, :, :));
            trace(Dmt * F(:, :, sense_idx)) >= 0.1 * trace(Dmt * F_stream_sum);
        end

    cvx_end
    

    %% ===== DEBUG: POWER PER STREAM =====
    %fprintf('\n===== POWER PER STREAM =====\n');    
    %P_comm_total = 0;
    %P_sens_total = 0;
    
    % ---- Communication Users ----
    %for u = 1:U
    %    P_u = 0;
    %    for m = 1:M
    %        Dmt = squeeze(D(m,:,:));
    %        P_u = P_u + trace(Dmt * F(:,:,u));
    %    end        
    %    P_u = real(P_u);
    %    P_comm_total = P_comm_total + P_u;        
    %    fprintf('User %d (Comm): Power = %.6f W\n', u, P_u);
    %end
    
    % ---- Sensing Streams / Targets ----
    %for q = 1:sensing_streams
    %    s_idx = U + q; % index in F        
    %    P_q = 0;
    %    for m = 1:M
    %        Dmt = squeeze(D(m,:,:));
    %        P_q = P_q + trace(Dmt * F(:,:,s_idx));
    %    end        
    %    P_q = real(P_q);
    %    P_sens_total = P_sens_total + P_q;        
    %    fprintf('Target %d (Sensing): Power = %.6f W\n', q, P_q);
    %end
    
    % ---- Summary ----
    %fprintf('\n===== SUMMARY =====\n');
    %fprintf('Total Communication Power = %.6f W\n', P_comm_total);
    %fprintf('Total Sensing Power       = %.6f W\n', P_sens_total);
    %fprintf('Total Power               = %.6f W\n', P_comm_total + P_sens_total);
    %fprintf('===========================\n\n');
    %%
    % Check feasibility of the solution
    if strcmp(cvx_status, 'Solved') % If the problem is feasible
        feasible = true;
        F_star = F;
        SSNR_opt = obj;
    else % If the problem is not feasible
        feasible = false;
        F_star = zeros(M*N, M*N, num_streams);
        SSNR_opt = 0;
    end
end