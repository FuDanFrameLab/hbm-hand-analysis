function plot_ring_workspace()
% Plot the ring finger workspace, tip trajectories and swept tentacle volume.
    clear all;
    close all;
    clc;

    fprintf('Computing the ring finger workspace.\n');

    a = 12.5;
    b = 8.5;
    c = 12.5;
    d = 8.5;

    l1 = 6;
    l2 = 16;
    l3 = 14;
    l4 = 4;

    sway_coeff = [-0.0000, -0.0001, 0.1557, -0.0082];
    rotation_coeff = [0.000003, -0.001101, 0.319578, -0.000168];
    index_sway_coeff = [-0.000001, -0.0007, 0.4725, -0.0003];

    link_coeffs = [
        -0.000133, 0.039094, -0.000419;
        -0.000471, 0.108997, -0.025009;
        -0.000387, 0.094274, -0.023346;
        -0.000334, 0.077406, -0.016683;
        -0.000272, 0.065032, -0.012332;
        -0.000239, 0.055208, -0.011899;
        -0.000201, 0.046624, -0.010049;
        -0.000170, 0.039375, -0.008486;
        -0.000144, 0.033253, -0.007167;
        -0.000121, 0.028083, -0.006053;
        -0.000102, 0.023717, -0.005112;
        -0.000087, 0.020030, -0.004317;
        -0.000073, 0.016916, -0.003646
    ];

    len = [8.06, 7.62, 7.2, 6.8, 6.43, 6.07, 5.74, 5.42, 5.13, 4.84, 4.58, 4.33, 4.0];

    friction_factors = [7, 2.5, 2.8, 3, 3.2, 3.8, 4, 4.5, 5, 5.5, 6, 6.5, 7];

    max_angles = [30, 80, 80, 80, 80, 80, 80, 80, 80, 80, 80, 80, 75];

    [ring_points, ring_traj1, ring_traj2, octopus_volume] = calculateRingFingerWorkspace(a, b, c, d, l1, l2, l3, l4, sway_coeff, rotation_coeff, index_sway_coeff, link_coeffs, len, friction_factors, max_angles);

    fprintf('Plotting the ring finger workspace.\n');
    plotRingFingerWorkspace(ring_points, ring_traj1, ring_traj2, octopus_volume);
end

function [ring_points, ring_traj1, ring_traj2, octopus_volume] = calculateRingFingerWorkspace(a, b, c, d, l1, l2, l3, l4, sway_coeff, rotation_coeff, index_sway_coeff, link_coeffs, len, friction_factors, max_angles)
    num_sway_angles = 21;
    num_beta_samples = 500;

    sway_angles = linspace(0, -20, num_sway_angles) * pi/180;

    all_points = [];

    fprintf('Generating the ring finger workspace point cloud.\n');

    rotate_x = @(theta) [1, 0, 0;
                         0, cos(theta), -sin(theta);
                         0, sin(theta), cos(theta)];

    for i = 1:num_sway_angles
        sway_angle = sway_angles(i);
        sway_points = [];

        for j = 1:num_beta_samples
            beta11 = (55 - 38 * rand()) * pi/180;
            beta21 = (55 - 38 * rand()) * pi/180;
            beta31 = (55 - 38 * rand()) * pi/180;

            [P_global, is_valid] = calculateRingPFromAngles(beta11, beta21, beta31, a, b, c, d, l1, l2, l3, l4);

            if is_valid
                P_point = [P_global(1), 0, P_global(2)];

                R = rotate_x(sway_angle);
                P_rotated = (R * P_point')';

                sway_points = [sway_points; P_rotated];
            end
        end

        if ~isempty(sway_points)
            all_points = [all_points; sway_points];
        end

        fprintf('Sampled sway angle %.1f deg.\n', sway_angles(i)*180/pi);
    end

    ring_points = all_points;

    num_steps = 100;
    beta_start = 55 * pi/180;
    beta_end = 18 * pi/180;
    beta_values = linspace(beta_start, beta_end, num_steps);

    ring_traj1 = zeros(num_steps, 3);

    for i = 1:num_steps
        beta = beta_values(i);
        [P_global, is_valid] = calculateRingPFromAngles(beta, beta, beta, a, b, c, d, l1, l2, l3, l4);

        if is_valid
            ring_traj1(i, :) = [P_global(1), 0, P_global(2)];
        else
            ring_traj1(i, :) = [NaN, NaN, NaN];
        end
    end

    ring_traj2 = calculateTorqueBasedTrajectory(a, b, c, d, l1, l2, l3, l4, sway_coeff, rotation_coeff, index_sway_coeff);

    octopus_volume = generateOctopusVolume(a, b, c, d, l1, l2, l3, l4, rotation_coeff, link_coeffs, len, friction_factors, max_angles);

    fprintf('Ring finger workspace complete.\n');
    fprintf('Workspace points: %d\n', size(ring_points, 1));
    fprintf('Trajectory 1 points: %d\n', size(ring_traj1, 1));
    fprintf('Trajectory 2 points: %d\n', size(ring_traj2, 1));
    fprintf('Points in the tentacle swept volume: %d\n', size(octopus_volume, 1));
end

function trajectory2_points = calculateTorqueBasedTrajectory(a, b, c, d, l1, l2, l3, l4, sway_coeff, rotation_coeff, index_sway_coeff)
    fprintf('Computing the torque-based trajectory.\n');

    sway_step = 0.1;
    rot_step = 0.1;
    min_beta = 18;

    sway_angle = 0;
    beta1 = 55;
    trajectory2_points = zeros(1000, 3);
    point_count = 0;

    rotate_x = @(theta) [1, 0, 0;
                         0, cos(theta), -sin(theta);
                         0, sin(theta), cos(theta)];

    while beta1 > min_beta
        [beta2, ~, valid] = calculateBeta12Beta13(beta1*pi/180, a, b, c, d);
        if ~valid
            break;
        end
        rot_angle = 180 - beta2*180/pi + 15;

        sway_torque = polyval(index_sway_coeff, -sway_angle);
        rot_torque = polyval(rotation_coeff, rot_angle);

        if sway_angle > -20 && sway_torque < rot_torque
            sway_angle = max(sway_angle - sway_step, -20);
        else
            beta1 = max(beta1 - rot_step, min_beta);
        end

        beta_rad = beta1 * pi/180;
        [P_global, is_valid] = calculateRingPFromAngles(beta_rad, beta_rad, beta_rad, a, b, c, d, l1, l2, l3, l4);

        if is_valid
            R = rotate_x(sway_angle * pi/180);
            P_point = [P_global(1), 0, P_global(2)];
            P_rotated = (R * P_point')';

            point_count = point_count + 1;
            trajectory2_points(point_count, :) = P_rotated;
        end

        if sway_angle <= -20 && beta1 <= min_beta + 0.5
            break;
        end
    end

    trajectory2_points = trajectory2_points(1:point_count, :);
end

function octopus_volume = generateOctopusVolume(a, b, c, d, l1, l2, l3, l4, rotation_coeff, link_coeffs, len, friction_factors, max_angles)
    fprintf('Generating the volume swept by the tentacle links.\n');

    abduction_angles = linspace(0, -20, 11) * pi/180;

    volume_points = [];

    rotate_x = @(theta) [1, 0, 0;
                         0, cos(theta), -sin(theta);
                         0, sin(theta), cos(theta)];

    theta_min = 0;
    theta_max = 80;
    theta_step = 2;
    theta_values = theta_min:theta_step:theta_max;

    for theta_deg = theta_values
        theta_rad = theta_deg * pi/180;

        if mod(theta_deg, 10) == 0
            fprintf('Computing the tentacle configuration at %.1f deg flexion.\n', theta_deg);
        end

        beta2 = 195 - theta_deg;

        beta11_deg = -0.000001 * beta2^3 + 0.001923 * beta2^2 - 0.103298 * beta2 + 8.930262;
        beta11 = beta11_deg * pi/180;

        torque = rotation_coeff(1)*theta_deg^3 + rotation_coeff(2)*theta_deg^2 + ...
                 rotation_coeff(3)*theta_deg + rotation_coeff(4);

        [P_global, S_global, is_valid] = calculateRingPointsFromBeta(beta11, a, b, c, d, l1, l2, l3, l4);

        if ~is_valid
            continue;
        end

        octopus_angles = zeros(1, 13);

        for i = 1:13
            coeff = link_coeffs(i, :);
            a_coeff = coeff(1);
            b_coeff = coeff(2);
            c_coeff = coeff(3);

            adjusted_torque = torque / friction_factors(i);
            c_coeff_adjusted = c_coeff - adjusted_torque;

            discriminant = b_coeff^2 - 4*a_coeff*c_coeff_adjusted;

            if discriminant >= 0
                root1 = (-b_coeff + sqrt(discriminant)) / (2*a_coeff);
                root2 = (-b_coeff - sqrt(discriminant)) / (2*a_coeff);

                valid_roots = [];
                if root1 >= 0 && root1 <= max_angles(i)
                    valid_roots = [valid_roots, root1];
                end
                if root2 >= 0 && root2 <= max_angles(i)
                    valid_roots = [valid_roots, root2];
                end

                if ~isempty(valid_roots)
                    octopus_angles(i) = min(valid_roots);
                else
                    octopus_angles(i) = max_angles(i);
                end
            else
                octopus_angles(i) = max_angles(i);
            end
        end

        link_points = calculateOctopusLinkPoints(P_global, S_global, octopus_angles, len);

        for i = 1:length(abduction_angles)
            abduction_angle = abduction_angles(i);

            points_3D = [link_points(:,1), zeros(size(link_points,1),1), link_points(:,2)];

            R = rotate_x(abduction_angle);
            points_rotated = (R * points_3D')';

            volume_points = [volume_points; points_rotated];
        end
    end

    octopus_volume = volume_points;
end

function link_points = calculateOctopusLinkPoints(P_global, S_global, octopus_angles, len)
    link_points = zeros(length(len) + 1, 2);
    link_points(1, :) = P_global;

    PS_vector = S_global - P_global;
    PS_angle = atan2(PS_vector(2), PS_vector(1));

    current_angle = PS_angle + 95 * pi/180;

    for i = 1:length(len)
        current_angle = current_angle - octopus_angles(i) * pi/180;

        dx = len(i) * cos(current_angle);
        dy = len(i) * sin(current_angle);
        link_points(i+1, :) = link_points(i, :) + [dx, dy];

        current_angle = current_angle + 45 * pi/180;
    end
end

function [P_global, S_global, is_valid] = calculateRingPointsFromBeta(beta11, a, b, c, d, l1, l2, l3, l4)
    is_valid = true;

    beta21 = beta11;
    beta31 = beta11;

    [beta12_1, beta13_1, valid1] = calculateBeta12Beta13(beta11, a, b, c, d);
    if ~valid1
        P_global = [NaN, NaN];
        S_global = [NaN, NaN];
        is_valid = false;
        return;
    end

    A1 = [0, l1];
    D1 = [d, l1];
    B1 = [a*cos(beta11), a*sin(beta11) + l1];
    C1 = [d + c*cos(beta13_1), c*sin(beta13_1) + l1];

    x_axis1 = (B1 - C1) / norm(B1 - C1);
    y_axis1 = [-x_axis1(2), x_axis1(1)];
    T1 = [x_axis1(1), y_axis1(1), C1(1);
          x_axis1(2), y_axis1(2), C1(2);
          0, 0, 1];

    [beta12_2, beta13_2, valid2] = calculateBeta12Beta13(beta21, a, b, c, d);
    if ~valid2
        P_global = [NaN, NaN];
        S_global = [NaN, NaN];
        is_valid = false;
        return;
    end

    A2_local = [0, l2];
    D2_local = [d, l2];
    B2_local = [a*cos(beta21), a*sin(beta21) + l2];
    C2_local = [d + c*cos(beta13_2), c*sin(beta13_2) + l2];

    A2_global = applyTransformation(T1, A2_local);
    D2_global = applyTransformation(T1, D2_local);
    B2_global = applyTransformation(T1, B2_local);
    C2_global = applyTransformation(T1, C2_local);

    x_axis2 = (B2_global - C2_global) / norm(B2_global - C2_global);
    y_axis2 = [-x_axis2(2), x_axis2(1)];
    T2 = [x_axis2(1), y_axis2(1), C2_global(1);
          x_axis2(2), y_axis2(2), C2_global(2);
          0, 0, 1];

    [beta12_3, beta13_3, valid3] = calculateBeta12Beta13(beta31, a, b, c, d);
    if ~valid3
        P_global = [NaN, NaN];
        S_global = [NaN, NaN];
        is_valid = false;
        return;
    end

    A3_local = [0, l3];
    D3_local = [d, l3];
    B3_local = [a*cos(beta31), a*sin(beta31) + l3];
    C3_local = [d + c*cos(beta13_3), c*sin(beta13_3) + l3];

    A3_global = applyTransformation(T2, A3_local);
    D3_global = applyTransformation(T2, D3_local);
    B3_global = applyTransformation(T2, B3_local);
    C3_global = applyTransformation(T2, C3_local);

    x_axis3 = (B3_global - C3_global) / norm(B3_global - C3_global);
    y_axis3 = [-x_axis3(2), x_axis3(1)];
    T3 = [x_axis3(1), y_axis3(1), C3_global(1);
          x_axis3(2), y_axis3(2), C3_global(2);
          0, 0, 1];

    P_local = [6, l4 + 5, 1]';
    S_local = [b, 7.2, 1]';

    P_global_homogeneous = T3 * P_local;
    P_global = P_global_homogeneous(1:2)';

    S_global_homogeneous = T3 * S_local;
    S_global = S_global_homogeneous(1:2)';
end

function plotRingFingerWorkspace(ring_points, ring_traj1, ring_traj2, octopus_volume)
    figure('Position', [100, 100, 1200, 900], 'Color', 'white');
    hold on;

    if ~isempty(octopus_volume)
        alpha_val_octopus = 25;
        shp_octopus = alphaShape(octopus_volume, alpha_val_octopus);
        plot(shp_octopus, 'FaceColor', [1.0 1.0 0.8], 'FaceAlpha', 0.5, ...
             'EdgeColor', [0.9 0.9 0.6], 'EdgeAlpha', 0.2, ...
             'DisplayName', 'Octopus Link Volume');
    end

    if ~isempty(ring_points)
        alpha_val_ring = 15;
        shp_ring = alphaShape(ring_points, alpha_val_ring);
        plot(shp_ring, 'FaceColor', [0.7 0.85 1.0], 'FaceAlpha', 0.6, ...
             'EdgeColor', [0.4 0.6 0.8], 'EdgeAlpha', 0.3, ...
             'DisplayName', 'Ring Finger Workspace');
    end

    color_traj1 = [0.3 0.3 0.8];
    color_traj2 = [1.0 0.5 0.5];

    if ~isempty(ring_traj1)
        valid_traj1 = ~any(isnan(ring_traj1), 2);
        if sum(valid_traj1) > 0
            plot3(ring_traj1(valid_traj1,1), ring_traj1(valid_traj1,2), ring_traj1(valid_traj1,3), ...
                  '-', 'LineWidth', 3.0, 'Color', color_traj1, 'DisplayName', 'Trajectory 1 (1:1:1)');

            plot3(ring_traj1(1,1), ring_traj1(1,2), ring_traj1(1,3), 'o', ...
                  'MarkerSize', 8, 'MarkerFaceColor', color_traj1, 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
            plot3(ring_traj1(end,1), ring_traj1(end,2), ring_traj1(end,3), 's', ...
                  'MarkerSize', 8, 'MarkerFaceColor', color_traj1, 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
        end
    end

    if ~isempty(ring_traj2)
        valid_traj2 = ~any(isnan(ring_traj2), 2);
        if sum(valid_traj2) > 0
            plot3(ring_traj2(valid_traj2,1), ring_traj2(valid_traj2,2), ring_traj2(valid_traj2,3), ...
                  '-', 'LineWidth', 3.0, 'Color', color_traj2, 'DisplayName', 'Trajectory 2 (Torque-based)');

            plot3(ring_traj2(1,1), ring_traj2(1,2), ring_traj2(1,3), 'o', ...
                  'MarkerSize', 8, 'MarkerFaceColor', color_traj2, 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
            plot3(ring_traj2(end,1), ring_traj2(end,2), ring_traj2(end,3), 's', ...
                  'MarkerSize', 8, 'MarkerFaceColor', color_traj2, 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
        end
    end

    xlabel('X (mm)', 'FontSize', 16, 'FontName', 'Times New Roman', 'FontWeight', 'bold');
    ylabel('Y (mm)', 'FontSize', 16, 'FontName', 'Times New Roman', 'FontWeight', 'bold');
    zlabel('Z (mm)', 'FontSize', 16, 'FontName', 'Times New Roman', 'FontWeight', 'bold');

    grid on;
    set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');

    xlim([-60, 60]);
    ylim([-60, 60]);
    zlim([-60, 60]);

    view(120, 30);
    axis equal;

    legend('Location', 'best', 'FontSize', 12, 'Box', 'on');

    title('Ring Finger Workspace with Octopus Link Volume', 'FontSize', 18, 'FontName', 'Times New Roman', 'FontWeight', 'bold');

    rotate3d on;

end

function [P_global, is_valid] = calculateRingPFromAngles(beta11, beta21, beta31, a, b, c, d, l1, l2, l3, l4)
    is_valid = true;

    [beta12, beta13, valid1] = calculateBeta12Beta13(beta11, a, b, c, d);
    if ~valid1
        P_global = [NaN, NaN];
        is_valid = false;
        return;
    end

    A1 = [0, l1];
    D1 = [d, l1];
    B1 = [a*cos(beta11), a*sin(beta11) + l1];
    C1 = [d + c*cos(beta13), c*sin(beta13) + l1];

    x_axis1 = (B1 - C1) / norm(B1 - C1);
    y_axis1 = [-x_axis1(2), x_axis1(1)];
    T1 = [x_axis1(1), y_axis1(1), C1(1);
          x_axis1(2), y_axis1(2), C1(2);
          0, 0, 1];

    [beta22, beta23, valid2] = calculateBeta12Beta13(beta21, a, b, c, d);
    if ~valid2
        P_global = [NaN, NaN];
        is_valid = false;
        return;
    end

    A2_local = [0, l2];
    D2_local = [d, l2];
    B2_local = [a*cos(beta21), a*sin(beta21) + l2];
    C2_local = [d + c*cos(beta23), c*sin(beta23) + l2];

    A2_global = applyTransformation(T1, A2_local);
    D2_global = applyTransformation(T1, D2_local);
    B2_global = applyTransformation(T1, B2_local);
    C2_global = applyTransformation(T1, C2_local);

    x_axis2 = (B2_global - C2_global) / norm(B2_global - C2_global);
    y_axis2 = [-x_axis2(2), x_axis2(1)];
    T2 = [x_axis2(1), y_axis2(1), C2_global(1);
          x_axis2(2), y_axis2(2), C2_global(2);
          0, 0, 1];

    [beta32, beta33, valid3] = calculateBeta12Beta13(beta31, a, b, c, d);
    if ~valid3
        P_global = [NaN, NaN];
        is_valid = false;
        return;
    end

    A3_local = [0, l3];
    D3_local = [d, l3];
    B3_local = [a*cos(beta31), a*sin(beta31) + l3];
    C3_local = [d + c*cos(beta33), c*sin(beta33) + l3];

    A3_global = applyTransformation(T2, A3_local);
    D3_global = applyTransformation(T2, D3_local);
    B3_global = applyTransformation(T2, B3_local);
    C3_global = applyTransformation(T2, C3_local);

    x_axis3 = (B3_global - C3_global) / norm(B3_global - C3_global);
    y_axis3 = [-x_axis3(2), x_axis3(1)];
    T3 = [x_axis3(1), y_axis3(1), C3_global(1);
          x_axis3(2), y_axis3(2), C3_global(2);
          0, 0, 1];

    P_local = [6, l4 + 5];
    P_global = applyTransformation(T3, P_local);
end

function [beta12, beta13, is_valid] = calculateBeta12Beta13(beta11, a, b, c, d)
    is_valid = true;
    K1 = d / a;
    K2 = d / c;
    K3 = (a^2 - b^2 + c^2 + d^2) / (2 * a * c);
    K4 = d / b;
    K5 = (c^2 - d^2 - a^2 - b^2) / (2 * a * b);

    cos_beta11 = cos(beta11);
    sin_beta11 = sin(beta11);

    M = cos_beta11 - K1 - K2 * cos_beta11 + K3;
    N = -2 * sin_beta11;
    P = K1 - (K2 + 1) * cos_beta11 + K3;

    discriminant13 = N^2 - 4 * M * P;
    if discriminant13 < 0
        beta13 = NaN;
        beta12 = NaN;
        is_valid = false;
        return;
    end

    tan_half_beta13 = (-N + sqrt(discriminant13)) / (2 * M);
    beta13 = 2 * atan(tan_half_beta13);

    if abs(a - c) < 1e-10 && abs(b - d) < 1e-10
        B = [c*cos(beta11), c*sin(beta11)];
        C = [d + a*cos(beta13), c*sin(beta13)];
        vecCB = B - C;
        beta12 = atan2(vecCB(2), vecCB(1));
    else
        Q = cos_beta11 - K1 + K4 * cos_beta11 + K5;
        R = K1 - (K4 - 1) * cos_beta11 + K5;
        discriminant12 = N^2 - 4 * Q * R;
        if discriminant12 < 0
            beta12 = NaN;
            is_valid = false;
            return;
        end
        tan_half_beta12 = (-N - sqrt(discriminant12)) / (2 * Q);
        beta12 = 2 * atan(tan_half_beta12);
    end

    beta12 = mod(beta12, 2*pi);
    beta13 = mod(beta13, 2*pi);
    if beta12 < pi
        beta12 = beta12 + pi;
    else
        beta12 = beta12 - pi;
    end

    if beta13 > pi
        beta13 = beta13 - pi;
    end
end

function point_global = applyTransformation(T, point_local)
    point_homogeneous = [point_local, 1]';
    transformed_point = T * point_homogeneous;
    point_global = transformed_point(1:2)';
end
