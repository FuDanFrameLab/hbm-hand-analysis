function [centers_bend, D_bend, meta] = computeRingBendGraspCentersAndDiameters_firstCapture()
% Determine the first closing-gap crossing for each bend candidate.
% Return centre coordinates and diameters in mm, together with the valid angle table.

    fprintf('Computing bend candidates with adaptive parallelism checks...\n');

%     a = 14.5; b = 9.5; c = 14.5; d = 9.5;
%     l1 = 6; l2 = 12.8; l3 = 14; l4 = 4.8;
%     rotation_coeff = [0.000003, -0.001101, 0.319578, -0.000168];
%     link_coeffs = [
%         -0.000133, 0.039094, -0.000419; -0.000471, 0.108997, -0.025009;
%         -0.000387, 0.094274, -0.023346; -0.000334, 0.077406, -0.016683;
%         -0.000272, 0.065032, -0.012332; -0.000239, 0.055208, -0.011899;
%         -0.000201, 0.046624, -0.010049; -0.000170, 0.039375, -0.008486;
%         -0.000144, 0.033253, -0.007167; -0.000121, 0.028083, -0.006053;
%         -0.000102, 0.023717, -0.005112; -0.000087, 0.020030, -0.004317;
%         -0.000073, 0.016916, -0.003646
%     ];
%     len = [8.06, 7.62, 7.2, 6.8, 6.43, 6.07, 5.74, 5.42, 5.13, 4.84, 4.58, 4.33, 4.0];
% %     friction_factors = [7, 2.5, 2.8, 3, 3.2, 3.8, 4, 4.5, 5, 5.5, 6, 6.5, 7];
%     friction_factors = [7, 2, 2.3, 2.8, 3.2, 4, 6, 7.5, 9, 12.5, 14, 15.5, 16];
%     max_angles = [30, 80, 80, 80, 80, 80, 80, 80, 80, 80, 80, 80, 75];

    a = 14.5;
    b = 9.5;
    c = 14.5;
    d = 9.5;

    l1 = 6;
    l2 = 12.8;
    l3 = 14;
    l4 = 4.8;

    rotation_coeff = [0.000003, -0.001101, 0.319578, -0.000168];

    link_coeffs = [
        -0.000133, 0.039094, -0.000419;
        -0.000471, 0.108997, -0.025009;    % Link 1
        -0.000387, 0.094274, -0.023346;    % Link 2
        -0.000334, 0.077406, -0.016683;    % Link 3
        -0.000272, 0.065032, -0.012332;    % Link 4
        -0.000239, 0.055208, -0.011899;    % Link 5
        -0.000201, 0.046624, -0.010049;    % Link 6
        -0.000170, 0.039375, -0.008486;    % Link 7
        -0.000144, 0.033253, -0.007167;    % Link 8
        -0.000121, 0.028083, -0.006053;    % Link 9
        -0.000102, 0.023717, -0.005112;    % Link 10
        -0.000087, 0.020030, -0.004317;    % Link 11
        -0.000073, 0.016916, -0.003646     % Link 12
    ];

    len = [8.06, 7.62, 7.2, 6.8, 6.43, 6.07, 5.74, 5.42, 5.13, 4.84, 4.58, 4.33, 4.0];

    max_angles = [30, 80, 80, 80, 80, 80, 80, 80, 80, 80, 80, 80, 75];

    % friction_factors = [7, 2.5, 2.8, 3, 3.2, 3.8, 4, 4.5, 5, 5.5, 6, 6.5, 7];
    % friction_factors = [7, 2, 2.3, 2.8, 3.2, 4, 6, 7.5, 9, 12.5, 14, 15.5, 16];
    friction_factors = [7, 2.8, 2.4, 2.5, 2.8, 3.5, 5, 6.8, 12, 14.5, 16, 18.5, 20];
    abduction_angles = linspace(0, -20, 11) * pi/180;
    theta_values = 0:0.1:60;

    rotate_x = @(th) [1,0,0; 0,cos(th),-sin(th); 0,sin(th),cos(th)];

    Indices_Body_Check = 1:6;

    centers_list = zeros(0,3);
    D_list = zeros(0,1);

    theta_valid = zeros(0,1);
    gap_valid = zeros(0,1);
    center2D_valid = zeros(0,2);
    activeStart_valid = zeros(0,1);

    theta_per_point = zeros(0,1);
    abduction_per_point_deg = zeros(0,1);
    for theta_deg = theta_values
        beta2 = 195 - theta_deg;
        beta11_deg = -0.000001 * beta2^3 + 0.001923 * beta2^2 - 0.103298 * beta2 + 8.930262;
        beta11 = beta11_deg * pi/180;

        [P2, S2, fourbarSegs2D, ok] = buildRingFourbarSegments2D(beta11, a,b,c,d, l1,l2,l3,l4);
        if ~ok, continue; end

        torque = rotation_coeff(1)*theta_deg^3 + rotation_coeff(2)*theta_deg^2 + ...
                 rotation_coeff(3)*theta_deg + rotation_coeff(4);
        oct_angles = computeOctopusAngles(torque, link_coeffs, friction_factors, max_angles);
        oct_pts = calculateOctopusLinkPoints2D(P2, S2, oct_angles, len);
        octSegs2D = polylineToSegments2D(oct_pts);

        Finger_Vector = P2 - fourbarSegs2D(1).a; % P - Q

        n1 = findActiveTentacleStartIdx(octSegs2D, Finger_Vector);

        if isnan(n1)
            continue;
        end

        segs_Tentacle_Active = octSegs2D(n1:end);
        segs_Finger_Body = fourbarSegs2D(Indices_Body_Check);

        [pTip, pBody, minDist] = closestBetweenSegmentSets2D(segs_Tentacle_Active, segs_Finger_Body);

        if ~isfinite(minDist), continue; end

        center2D = 0.5 * (pTip + pBody);

        theta_valid(end+1,1) = theta_deg; %#ok<AGROW>
        gap_valid(end+1,1) = minDist; %#ok<AGROW>
        center2D_valid(end+1,:) = center2D; %#ok<AGROW>
        activeStart_valid(end+1,1) = n1; %#ok<AGROW>

        center3D_base = [center2D(1), 0, center2D(2)];

        for abd = abduction_angles
            R = rotate_x(abd);
            c3 = (R * center3D_base')';

            centers_list = [centers_list; c3];
            D_list = [D_list; minDist];
            theta_per_point(end+1,1) = theta_deg; %#ok<AGROW>
            abduction_per_point_deg(end+1,1) = abd*180/pi; %#ok<AGROW>

        end
    end

    centers_bend = centers_list;
    D_bend = D_list;
    fprintf('Generated %d points.\n', size(centers_bend,1));

    meta = struct();
    meta.theta = theta_values;
    meta.abduction_deg = abduction_angles(:)*180/pi;

    meta.validThetaTable = table( ...
        theta_valid, ...
        gap_valid, ...
        center2D_valid(:,1), ...
        center2D_valid(:,2), ...
        activeStart_valid, ...
        'VariableNames',{ ...
        'Theta_deg', ...
        'Gap_mm', ...
        'CenterX_mm', ...
        'CenterZ_mm', ...
        'ActiveStartSegment'});

    meta.theta_per_point_deg = theta_per_point;
    meta.abduction_per_point_deg = abduction_per_point_deg;

    fprintf('Valid closing-gap angles: %d\n',height(meta.validThetaTable));
    if ~isempty(gap_valid)
        fprintf('Bend gap range: %.3f to %.3f mm\n', ...
            min(gap_valid),max(gap_valid));
    end
end

function idx = findActiveTentacleStartIdx(octSegs, fingerVec)

    idx = NaN;
    threshold_parallel = 0.65;

    v_finger = fingerVec / norm(fingerVec);

    for i = 1:numel(octSegs)
        seg = octSegs(i);
        mid_pt = 0.5 * (seg.a + seg.b);

        if mid_pt(1) > 0 && mid_pt(2) < 70

            v_seg = seg.b - seg.a;
            len_seg = norm(v_seg);
            if len_seg < 1e-6, continue; end
            v_seg = v_seg / len_seg;

            dot_val = abs(dot(v_seg, v_finger));

            if dot_val > threshold_parallel
                idx = i;
                return;
            end
        end
    end
end

function [pA_best, pB_best, d_best] = closestBetweenSegmentSets2D(segsA, segsB)
    d_best = inf; pA_best = [NaN NaN]; pB_best = [NaN NaN];
    for i = 1:numel(segsA)
        for j = 1:numel(segsB)
            [p1, p2, dist] = closestPointsBetweenSegments2D(segsA(i).a, segsA(i).b, segsB(j).a, segsB(j).b);
            if dist < d_best, d_best = dist; pA_best = p1; pB_best = p2; end
        end
    end
end

function [p1, p2, dist] = closestPointsBetweenSegments2D(a,b,c,d)
    A = [a, 0]; B = [b, 0]; C = [c, 0]; D = [d, 0];
    [P1, P2, dist] = closestPointsBetweenSegments3D(A,B,C,D);
    p1 = P1(1:2); p2 = P2(1:2);
end

function [p1, p2, dist] = closestPointsBetweenSegments3D(a,b,c,d)
    u = b - a; v = d - c; w = a - c;
    a1 = dot(u,u); b1 = dot(u,v); c1 = dot(v,v);
    d1 = dot(u,w); e1 = dot(v,w);
    D = a1*c1 - b1*b1;
    SMALL = 1e-12;
    if D < SMALL
        s = 0; t = (c1>SMALL)*(e1/c1);
    else
        s = (b1*e1 - c1*d1)/D; t = (a1*e1 - b1*d1)/D;
    end
    s = max(0, min(1, s)); t = max(0, min(1, t));
    p1 = a + s*u; p2 = c + t*v;
    dist = norm(p1 - p2);
end

function angles = computeOctopusAngles(torque, link_coeffs, friction_factors, max_angles)
    angles = zeros(1, 13);
    for i = 1:13
        coeff = link_coeffs(i, :);
        aa = coeff(1); bb = coeff(2); cc = coeff(3);
        adj_torque = torque / friction_factors(i);
        cc_adj = cc - adj_torque;
        disc = bb^2 - 4*aa*cc_adj;
        if disc >= 0
            r1 = (-bb + sqrt(disc)) / (2*aa); r2 = (-bb - sqrt(disc)) / (2*aa);
            valid = [];
            if r1 >= 0 && r1 <= max_angles(i), valid(end+1) = r1; end
            if r2 >= 0 && r2 <= max_angles(i), valid(end+1) = r2; end
            if ~isempty(valid), angles(i) = min(valid); else, angles(i) = max_angles(i); end
        else
            angles(i) = max_angles(i);
        end
    end
end

function pts = calculateOctopusLinkPoints2D(P_global, S_global, octopus_angles, len)
    pts = zeros(length(len) + 1, 2);
    pts(1,:) = P_global;
    PS = S_global - P_global;
    PS_angle = atan2(PS(2), PS(1));
    current_angle = PS_angle + 95*pi/180;
    for i = 1:length(len)
        current_angle = current_angle - octopus_angles(i)*pi/180;
        dx = len(i) * cos(current_angle);
        dy = len(i) * sin(current_angle);
        pts(i+1,:) = pts(i,:) + [dx, dy];
        current_angle = current_angle + 45*pi/180;
    end
end

function segs = polylineToSegments2D(polyPts)
    n = size(polyPts,1) - 1;
    segs = repmat(struct('a',[0 0],'b',[0 0]), n, 1);
    for i = 1:n
        segs(i).a = polyPts(i,:); segs(i).b = polyPts(i+1,:);
    end
end

function [P_global, S_global, segs, ok] = buildRingFourbarSegments2D(beta11, a,b,c,d, l1,l2,l3,l4)
    ok = true; beta21 = beta11; beta31 = beta11;
    [~, beta13_1, v1] = calculateBeta12Beta13_local(beta11, a,b,c,d);
    if ~v1, ok=false; P_global=[]; S_global=[]; segs=[]; return; end

    D1 = [d, l1];
    B1 = [a*cos(beta11), a*sin(beta11) + l1];
    C1 = [d + c*cos(beta13_1), c*sin(beta13_1) + l1];
    v = B1 - C1; x1 = v/norm(v); y1 = [-x1(2), x1(1)];
    T1 = [x1(1), y1(1), C1(1); x1(2), y1(2), C1(2); 0,0,1];

    [~, beta13_2, v2] = calculateBeta12Beta13_local(beta21, a,b,c,d);
    if ~v2, ok=false; P_global=[]; S_global=[]; segs=[]; return; end
    B2_loc = [a*cos(beta21), a*sin(beta21)+l2]; C2_loc = [d+c*cos(beta13_2), c*sin(beta13_2)+l2];
    B2 = applyT(T1, B2_loc); C2 = applyT(T1, C2_loc); D2 = applyT(T1, [d, l2]);
    v = B2 - C2; x2 = v/norm(v); y2 = [-x2(2), x2(1)];
    T2 = [x2(1), y2(1), C2(1); x2(2), y2(2), C2(2); 0,0,1];

    [~, beta13_3, v3] = calculateBeta12Beta13_local(beta31, a,b,c,d);
    if ~v3, ok=false; P_global=[]; S_global=[]; segs=[]; return; end
    B3_loc = [a*cos(beta31), a*sin(beta31)+l3]; C3_loc = [d+c*cos(beta13_3), c*sin(beta13_3)+l3];
    B3 = applyT(T2, B3_loc); D3 = applyT(T2, [d, l3]);
    v = B3 - applyT(T2, C3_loc); x3 = v/norm(v); y3 = [-x3(2), x3(1)];
    C3 = applyT(T2, C3_loc);
    T3 = [x3(1), y3(1), C3(1); x3(2), y3(2), C3(2); 0,0,1];

    P_global = applyT(T3, [6, l4+5]);
    S_global = applyT(T3, [b, 7.2]);
    Q = [d, 0];

    segPairs = {Q, D1; B1, D1; B1, D2; D2, B2; B2, D3; D3, B3; B3, S_global; P_global, S_global};
    segs = repmat(struct('a',[0 0],'b',[0 0]), size(segPairs,1), 1);
    for i=1:size(segPairs,1), segs(i).a=segPairs{i,1}; segs(i).b=segPairs{i,2}; end
end

function p = applyT(T, pt)
    ph = T * [pt(1); pt(2); 1];
    p = ph(1:2)';
end

function [beta12, beta13, is_valid] = calculateBeta12Beta13_local(beta11, a,b,c,d)
    is_valid = true;
    K1 = d/a; K2 = d/c; K3 = (a^2-b^2+c^2+d^2)/(2*a*c);
    cb = cos(beta11); sb = sin(beta11);
    M = cb - K1 - K2*cb + K3; N = -2*sb; P = K1 - (K2+1)*cb + K3;
    disc = N^2 - 4*M*P;
    if disc < 0, beta12=NaN; beta13=NaN; is_valid=false; return; end
    beta13 = 2*atan2(-N + sqrt(disc), 2*M);
    K4 = d/b; K5 = (c^2-d^2-a^2-b^2)/(2*a*b);
    Q_val = cb - K1 + K4*cb + K5; R_val = K1 - (K4-1)*cb + K5;
    disc12 = N^2 - 4*Q_val*R_val;
    if disc12 < 0, beta12=NaN; is_valid=false; return; end
    beta12 = 2*atan2(-N - sqrt(disc12), 2*Q_val);
end