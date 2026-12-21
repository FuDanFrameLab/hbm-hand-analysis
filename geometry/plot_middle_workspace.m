function plot_middle_workspace()
% Plot the middle finger workspace with proportional and torque-based trajectories.
    clear all;
    close all;
    clc;

    fprintf('Computing the theoretical workspace.\n');

    a = 12.5;
    b = 8.5;
    c = 12.5;
    d = 8.5;

    l1 = 7.25;
    l2 = 14.25;
    l3 = 14;
    l4 = 14.25;

    sway_coeff = [-0.000001, -0.000186, 0.205729, -0.016152];
    rotation_coeff = [0.000003, -0.001101, 0.319578, -0.000168];
    index_sway_coeff = [-0.000001, -0.0007, 0.4725, -0.0003];

    [all_rotated_points, trajectory1_points, trajectory2_points] = calculateTheoreticalWorkspace(a, b, c, d, l1, l2, l3, l4, sway_coeff, rotation_coeff, index_sway_coeff);

    fprintf('Plotting the workspace.\n');
    plotOptimizedWorkspace(all_rotated_points, trajectory1_points, trajectory2_points);
end

function [all_rotated_points, trajectory1_points, trajectory2_points] = calculateTheoreticalWorkspace(a, b, c, d, l1, l2, l3, l4, sway_coeff, rotation_coeff, index_sway_coeff)
    num_sway_angles = 21;
    num_beta_samples = 1000;

    sway_angles = linspace(0, -20, num_sway_angles) * pi/180;

    all_points = [];

    rotation_center = [0, -2.75, 0];

    fprintf('Generating the workspace point cloud.\n');
    fprintf('Sway angles: %d, random samples per angle: %d\n', num_sway_angles, num_beta_samples);
    fprintf('Center of rotation: (%.2f, %.2f, %.2f)\n', rotation_center);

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

            [P_global, is_valid] = calculatePFromAngles(beta11, beta21, beta31, a, b, c, d, l1, l2, l3, l4);

            if is_valid
                P_point = [P_global(1), 0, P_global(2)];

                P_translated = P_point - rotation_center;
                R = rotate_x(sway_angle);
                P_rotated = (R * P_translated')' + rotation_center;

                sway_points = [sway_points; P_rotated];
            end
        end

        if ~isempty(sway_points)
            all_points = [all_points; sway_points];
        end

        fprintf('Sampled sway angle %.1f deg: %d valid points.\n', sway_angles(i)*180/pi, size(sway_points, 1));
    end

    fprintf('Adding the initial point with all three input angles at 55 deg.\n');
    beta55 = 55 * pi/180;
    [P_global_start, is_valid_start] = calculatePFromAngles(beta55, beta55, beta55, a, b, c, d, l1, l2, l3, l4);
    if is_valid_start
        start_point = [P_global_start(1), 0, P_global_start(2)];
        start_translated = start_point - rotation_center;
        start_rotated = start_translated + rotation_center;
        all_points = [all_points; start_rotated];
        fprintf('Initial point: (%.2f, %.2f, %.2f)\n', start_rotated(1), start_rotated(2), start_rotated(3));
    else
        fprintf('Warning: invalid initial point at 55 deg.\n');
    end

    all_rotated_points = all_points;

    num_steps = 100;
    beta_start = 55 * pi/180;
    beta_end = 18 * pi/180;
    beta_values = linspace(beta_start, beta_end, num_steps);

    trajectory1_points = zeros(num_steps, 3);
    min_z1 = Inf;
    min_index1 = 1;

    for i = 1:num_steps
        beta = beta_values(i);
        [P_global, is_valid] = calculatePFromAngles(beta, beta, beta, a, b, c, d, l1, l2, l3, l4);

        if is_valid
            P_point = [P_global(1), 0, P_global(2)];
            P_translated = P_point - rotation_center;
            P_rotated = P_translated + rotation_center;
            trajectory1_points(i, :) = P_rotated;

            current_z = P_rotated(3);
            if current_z < min_z1
                min_z1 = current_z;
                min_index1 = i;
            end
        else
            trajectory1_points(i, :) = [NaN, NaN, NaN];
        end
    end

    sway_step = 0.1;
    rot_step = 0.1;
    min_beta = 18;

    sway_angle = 0;
    beta1 = 55;
    trajectory2_points = zeros(1000, 3);
    point_count = 0;
    min_z2 = Inf;
    min_index2 = 1;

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
        [P_global, is_valid] = calculatePFromAngles(beta_rad, beta_rad, beta_rad, a, b, c, d, l1, l2, l3, l4);

        if is_valid
            P_point = [P_global(1), 0, P_global(2)];
            P_translated = P_point - rotation_center;
            R = rotate_x(sway_angle * pi/180);
            P_rotated = (R * P_translated')' + rotation_center;

            point_count = point_count + 1;
            trajectory2_points(point_count, :) = P_rotated;

            current_z = P_rotated(3);
            if current_z < min_z2
                min_z2 = current_z;
                min_index2 = point_count;
            end
        end

        if sway_angle <= -20 && beta1 <= min_beta + 0.5
            break;
        end
    end

    trajectory2_points = trajectory2_points(1:point_count, :);

    fprintf('Theoretical workspace complete.\n');
    fprintf('Workspace points: %d\n', size(all_rotated_points, 1));
    fprintf('Trajectory 1 points: %d\n', size(trajectory1_points, 1));
    fprintf('Trajectory 2 points: %d\n', size(trajectory2_points, 1));
end

function plotOptimizedWorkspace(all_rotated_points, trajectory1_points, trajectory2_points)
    figure('Position', [100, 100, 1400, 900]);
    set(gcf, 'Color', 'white');

    subplot(2,3,[1,2,4,5]);
    hold on;

    rotation_center = [0, 2.75, 0];
    plot3(rotation_center(1), rotation_center(2), rotation_center(3), ...
          '^', 'MarkerSize', 15, 'MarkerFaceColor', [1 0.5 0], 'MarkerEdgeColor', 'k', ...
          'DisplayName', 'Rotation Center (0, -2.75, 0)');

    if ~isempty(all_rotated_points)
        alpha_val = 15;
        shp = alphaShape(all_rotated_points, alpha_val);

        plot(shp, 'FaceColor', [0.7 0.85 1.0], 'FaceAlpha', 0.6, ...
             'EdgeColor', [0.4 0.6 0.8], 'EdgeAlpha', 0.3, ...
             'DisplayName', 'Theoretical Workspace');
    end

    color_traj1 = [0.9 0.3 0.2];
    color_traj2 = [0.2 0.7 0.3];

    if ~isempty(trajectory1_points)
        plot3(trajectory1_points(:,1), trajectory1_points(:,2), trajectory1_points(:,3), ...
              '-', 'LineWidth', 4.0, 'Color', color_traj1, 'DisplayName', 'Theoretical Trajectory 1 (1:1:1)');
        plot3(trajectory1_points(1,1), trajectory1_points(1,2), trajectory1_points(1,3), ...
              'o', 'MarkerSize', 12, 'MarkerFaceColor', color_traj1, 'MarkerEdgeColor', 'k', 'LineWidth', 2, ...
              'DisplayName', 'Trajectory 1 Start (55°)');
        plot3(trajectory1_points(end,1), trajectory1_points(end,2), trajectory1_points(end,3), ...
              's', 'MarkerSize', 10, 'MarkerFaceColor', color_traj1, 'MarkerEdgeColor', 'k', 'LineWidth', 2, ...
              'DisplayName', 'Trajectory 1 End');
    end

    if ~isempty(trajectory2_points)
        plot3(trajectory2_points(:,1), trajectory2_points(:,2), trajectory2_points(:,3), ...
              '-', 'LineWidth', 4.0, 'Color', color_traj2, 'DisplayName', 'Theoretical Trajectory 2 (Torque-based)');
        plot3(trajectory2_points(1,1), trajectory2_points(1,2), trajectory2_points(1,3), ...
              'o', 'MarkerSize', 12, 'MarkerFaceColor', color_traj2, 'MarkerEdgeColor', 'k', 'LineWidth', 2, ...
              'DisplayName', 'Trajectory 2 Start (55°)');
        plot3(trajectory2_points(end,1), trajectory2_points(end,2), trajectory2_points(end,3), ...
              's', 'MarkerSize', 10, 'MarkerFaceColor', color_traj2, 'MarkerEdgeColor', 'k', 'LineWidth', 2, ...
              'DisplayName', 'Trajectory 2 End');
    end

    xlabel('X (mm)', 'FontSize', 14, 'FontName', 'Times New Roman', 'FontWeight', 'bold');
    ylabel('Y (mm)', 'FontSize', 14, 'FontName', 'Times New Roman', 'FontWeight', 'bold');
    zlabel('Z (mm)', 'FontSize', 14, 'FontName', 'Times New Roman', 'FontWeight', 'bold');

    grid on;
    grid minor;
    set(gca, 'GridAlpha', 0.3, 'MinorGridAlpha', 0.1, 'GridColor', [0.7 0.7 0.7]);

    set(gca, 'FontSize', 12, 'FontName', 'Times New Roman', 'LineWidth', 1.0);
    set(gca, 'Box', 'on');

    if ~isempty(all_rotated_points)
        all_points = all_rotated_points;
        margin = 0.1 * range(all_points);
        xlim([min(all_points(:,1))-margin(1), max(all_points(:,1))+margin(1)]);
        ylim([min(all_points(:,2))-margin(2), max(all_points(:,2))+margin(2)]);
        zlim([min(all_points(:,3))-margin(3), max(all_points(:,3))+margin(3)]);
    end

    view(45, 30);
    axis equal;

    legend('Location', 'northeast', 'FontSize', 11, 'Box', 'on');

    title('Theoretical Finger Workspace with Trajectories (Rotation Center: (0, -2.75, 0))', ...
          'FontSize', 16, 'FontName', 'Times New Roman', 'FontWeight', 'bold');

    subplot(2,3,3);
    hold on;

    plot(rotation_center(1), rotation_center(2), '^', 'MarkerSize', 12, ...
         'MarkerFaceColor', [1 0.5 0], 'MarkerEdgeColor', 'k', ...
         'DisplayName', 'Rotation Center');

    if ~isempty(all_rotated_points)
        xy_points = all_rotated_points(:,1:2);
        shp_xy = alphaShape(xy_points, 10);
        plot(shp_xy, 'FaceColor', [0.7 0.85 1.0], 'FaceAlpha', 0.6, ...
             'EdgeColor', [0.4 0.6 0.8], 'EdgeAlpha', 0.3);
    end

    if ~isempty(trajectory1_points)
        plot(trajectory1_points(:,1), trajectory1_points(:,2), '-', 'LineWidth', 3, 'Color', color_traj1);
    end
    if ~isempty(trajectory2_points)
        plot(trajectory2_points(:,1), trajectory2_points(:,2), '-', 'LineWidth', 3, 'Color', color_traj2);
    end
    xlabel('X (mm)', 'FontSize', 11, 'FontName', 'Times New Roman');
    ylabel('Y (mm)', 'FontSize', 11, 'FontName', 'Times New Roman');
    title('XY Plane Projection', 'FontSize', 12, 'FontName', 'Times New Roman');
    grid on;
    axis equal;

    subplot(2,3,6);
    hold on;

    if ~isempty(all_rotated_points)
        xz_points = all_rotated_points(:,[1,3]);
        shp_xz = alphaShape(xz_points, 10);
        plot(shp_xz, 'FaceColor', [0.7 0.85 1.0], 'FaceAlpha', 0.6, ...
             'EdgeColor', [0.4 0.6 0.8], 'EdgeAlpha', 0.3);
    end

    if ~isempty(trajectory1_points)
        plot(trajectory1_points(:,1), trajectory1_points(:,3), '-', 'LineWidth', 3, 'Color', color_traj1);
    end
    if ~isempty(trajectory2_points)
        plot(trajectory2_points(:,1), trajectory2_points(:,3), '-', 'LineWidth', 3, 'Color', color_traj2);
    end
    xlabel('X (mm)', 'FontSize', 11, 'FontName', 'Times New Roman');
    ylabel('Z (mm)', 'FontSize', 11, 'FontName', 'Times New Roman');
    title('XZ Plane Projection', 'FontSize', 12, 'FontName', 'Times New Roman');
    grid on;
    axis equal;

    set(gcf, 'Position', [100, 100, 1600, 1000]);

    rotate3d on;

    fprintf('Workspace plot complete.\n');
end

function [P_global, is_valid] = calculatePFromAngles(beta11, beta21, beta31, a, b, c, d, l1, l2, l3, l4)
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

    P_local = [0, l4];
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
