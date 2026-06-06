function [UE_pos, AP_pos, target_pos] = generate_positions_square( ...
    T, U, M_t, line_length, ~, ~, min_dist, max_dist)
    

    side   = line_length;
    margin = 5;
    
    % Chọn một trong ba:
    %AP_pos = place_APs_row(params.M_t, side, margin);          % (1) 1 hàng y=0
    %AP_pos = place_APs_two_rows(M_t, side, margin);   % (2) 2 hàng (khuyên dùng)
     AP_pos = place_APs_spread(M_t, side, margin);     % (3) rải đều
    
    % UE ở nửa dưới
    UE_pos = [ margin + (side-2*margin)*rand(U,1), ...
               margin + 0.35*(side-2*margin)*rand(U,1) ];
    
    % Target ở nửa trên (tách theo x để non-coherent rõ hơn)
    tx = sort(rand(T,1)) * (side-2*margin) + margin;
    target_pos = [ tx, margin + 0.35*(side-2*margin) + 0.65*(side-2*margin)*rand(T,1) ];

    AP_pos
    UE_pos
    target_pos
    %{
    side = line_length;        
    margin = 5;     
    AP_pos = place_APs(M_t, side, margin)
    target_pos = [ 20 85;  80 60;  55 90 ];

    cur_min_dist = -inf;
    while (cur_min_dist < min_dist) || (cur_min_dist > max_dist)
        UE_pos = [ margin + (side-2*margin)*rand(U,1), ...
                   margin + 0.45*(side-2*margin)*rand(U,1) ];
        %UE_pos     = margin + (side-2*margin) * rand(U, 2);
        %target_pos = margin + (side-2*margin) * rand(T, 2);

        D = pdist2(UE_pos, target_pos);   % U x T
        cur_min_dist = min(D, [], 'all'); % scalar
        cur_min_dist
    end
    %}
end

function AP_pos = place_APs22(M_t, side, margin)
        %AP_pos = [  50   25 ;     28.35  62.5;  71.65  62.5 ;    ];
        AP_pos = [  50   25 ;    50 75 ];
        % scale if side ≠ 100
        AP_pos = AP_pos * (side/100);
end


function AP_pos = place_APs(M_t, side, margin)
    AP_pos = [linspace(margin, side, M_t).', zeros(M_t,1)];
    %if M_t == 5
    %    AP_pos = [  10   70 ;    40   90 ;    40   33 ;    88   49 ;    96   96 ;  ];
    %    AP_pos = AP_pos * (side/100);
    %else
    %    p   = haltonset(2,'Skip',1e3,'Leap',37);
    %    pts = net(p, M_t);
    %    AP_pos = margin + (side-2*margin) * pts; % M_t x 2
    %end
end

function AP_pos = place_APs_spread(M_t, side, margin)
    p   = haltonset(2,'Skip',1e3,'Leap',37);
    pts = net(p, M_t);
    AP_pos = margin + (side - 2*margin) * pts;   % M_t x 2, trong [margin, side-margin]^2
end

function AP_pos = place_APs_two_rows(M_t, side, margin)
    Mb = floor(M_t/2); Mt = M_t - Mb;
    xb = linspace(margin, side - margin, Mb).';
    xt = linspace(margin, side - margin, Mt).';
    yb = 0      * ones(Mb,1);            % hàng dưới (gần UE)
    yt = side   * ones(Mt,1);            % hàng trên (gần target)
    AP_pos = [ [xb, yb]; [xt, yt] ];
end
