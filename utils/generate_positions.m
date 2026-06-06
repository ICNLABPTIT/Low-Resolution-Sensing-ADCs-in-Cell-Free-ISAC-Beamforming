
function [UE_pos, AP_pos, target_pos] = generate_positions(T, U, M_t, line_length, distance_target, distance_UE, min_dist, max_dist)
    if(M_t == 1)
        AP_pos = [[50], zeros(M_t, 1)];
    elseif(M_t == 2)
        AP_pos = [[25; 75], zeros(M_t, 1)];
    elseif(M_t == 3)
        AP_pos = [[20; 50; 80], zeros(M_t, 1)];
    elseif(M_t == 4)
        AP_pos = [[12; 37; 63; 88], zeros(M_t, 1)];
    elseif(M_t == 5)
        AP_pos = [[10; 30; 50; 70; 90], zeros(M_t, 1)];
    elseif(M_t == 6)
        AP_pos = [[8.33; 25; 41.67; 58.33; 75 ;91.67], zeros(M_t, 1)];
    elseif(M_t == 7)
        AP_pos = [[7.14; 21.43; 35.71; 50 ;64.29; 78.57; 92.86], zeros(M_t, 1)];
    elseif(M_t == 8)
        AP_pos = [[6.25; 18.75; 31.25; 43.75; 56.25; 68.75; 81.25; 93.75], zeros(M_t, 1)];
    end

    cur_min_dist = -1000;
    while (cur_min_dist < min_dist) || (cur_min_dist > max_dist)
        target_pos = [rand(T, 1)*line_length, distance_target*ones(T, 1)];  
        UE_pos = [rand(U, 1)*line_length, distance_UE*ones(U, 1)];
        [~, distance] = compute_angle_dist(UE_pos, target_pos);
        %cur_min_dist = min(distance);
        cur_min_dist = min(distance, [], 'all');
    end
    %cur_min_dist
end


% The following position functions will be called in each repetition
function [UE_pos, AP_pos, target_pos] = generate_positions0(T, U, M_t, line_length, distance_target, distance_UE, min_dist, max_dist)
    AP_pos = [[25; 75], zeros(M_t, 1)];
    cur_min_dist = -1000;
    while (cur_min_dist < min_dist) || (cur_min_dist > max_dist)
        target_pos = [rand(T, 1)*line_length, distance_target*ones(T, 1)];  
        UE_pos = [rand(U, 1)*line_length, distance_UE*ones(U, 1)];
        [~, distance] = compute_angle_dist(UE_pos, target_pos);
        cur_min_dist = min(distance);
    end
end

