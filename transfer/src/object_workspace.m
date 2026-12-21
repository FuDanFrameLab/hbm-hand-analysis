function object_workspace()
% Extended Data Fig. 3c. Overlay convex hulls at minimum and maximum object size.
% The kinematic inputs are in mm. The plotted outlines and exported vertices are in cm.

    % 1. Define Parameters
    config = defineParameters();

    % 2. Precompute Workspaces
    fprintf('=== Precomputing workspaces... ===\n');
    results = precomputeAllWorkspaces(config);
    fprintf('=== Computation Complete ===\n\n');

    % 3. Theoretical Analysis Output
    runTheoreticalAnalysis(config);

    % 4. Generate Figures and Export PDF
    fprintf('=== Generating Figures... ===\n');

    plotGridWorkspaces(results, config, 'min');
    plotGridWorkspaces(results, config, 'max');
    exportOverlay(results,'min');
    exportOverlay(results,'max');
    plotOverlayWorkspaces(results, config);

    % === MODIFIED PLOT FUNCTION ===
    plotAreaVsJoints(results, config);

    fprintf('=== Analysis Complete ===\n');
end

% 1. Configuration

function config = defineParameters()
    config.a = 3.45;
    config.b = 0.147;
    rCenter = @(theta) 0.5 * config.a * (exp(config.b * (theta + 2*pi)) + exp(config.b * theta));

    config.njoints = 22;
    config.jointLim = pi/6;

    % Range: 6 to 21 (Total 16 configs, fits 4x4)
    config.graspJointNums = 6:21;
    config.nstep = 10;

    config.numConfigs = length(config.graspJointNums);

    % Color Palette Interpolation (Macaron Style) - Used for Grid Plots
    base_colors = [
        0.85 0.95 0.85;  % Light Green
        0.95 0.85 0.95;  % Light Purple
        0.98 0.95 0.85;  % Light Beige
        0.98 0.92 0.8;   % Light Orange
        0.8  0.95 0.95;  % Light Cyan
        0.98 0.9  0.9;   % Light Pink
    ];

    x = linspace(1, size(base_colors,1), size(base_colors,1));
    xq = linspace(1, size(base_colors,1), config.numConfigs);
    config.colors = interp1(x, base_colors, xq, 'linear');

    % Grid Layout
    config.n_rows = 4;
    config.n_cols = 4;

    % Unit Lengths
    unitLength = zeros(config.njoints, 1);
    for i = 1:config.njoints
        unitLength(i) = sqrt(rCenter((i-1)*pi/6)^2 - ...
                            2*rCenter((i-1)*pi/6)*rCenter(i*pi/6)*cos(pi/6) + ...
                            rCenter(i*pi/6)^2);
    end
    config.unitLength = unitLength;

    % Min diameter (approx 8.92 mm)
    config.d_min = config.a * (1 + exp(config.b*pi));
end

% 2. Theoretical Analysis (Console Output)

function runTheoreticalAnalysis(config)
    fprintf('=== Object Size Analysis ===\n');
    fprintf('Min Grasp Joints: 6 (180 deg)\n');
    fprintf('Min Object Diameter: %.2f mm\n', config.d_min);

    fprintf('\nMax Object Diameter per Config:\n');
    for n = 6:2:config.graspJointNums(end)
        theta_n = n * pi/6;
        L_inner = config.a * sqrt(config.b^2 + 1) / config.b * (exp(config.b * theta_n) - 1);
        d_max = 2 * L_inner / pi;

        fprintf('  n=%2d: d_max = %.2f mm, Range [%.2f, %.2f] mm\n', ...
                n, d_max, config.d_min, d_max);
    end
    fprintf('\n');
end

% 3. Computation Core

function results = precomputeAllWorkspaces(config)

    emptyStruct = struct('nGraspJoints', 0, 'nFreeJoints', 0, ...
                         'd_max', 0, 'centers_min', [], 'centers_max', [], ...
                         'area_min', 0, 'area_max', 0);
    results = repmat(emptyStruct, 1, config.numConfigs);

    for idx = 1:config.numConfigs
        nGrasp = config.graspJointNums(idx);
        nFree = config.njoints - nGrasp;

        fprintf('  Calculating: Grasp Joints %d (Free %d)...\n', nGrasp, nFree);

        results(idx).nGraspJoints = nGrasp;
        results(idx).nFreeJoints = nFree;

        theta_n = nGrasp * pi/6;
        L_inner = config.a * sqrt(config.b^2 + 1) / config.b * ...
                  (exp(config.b * theta_n) - 1);
        d_max_current = 2 * L_inner / pi;
        results(idx).d_max = d_max_current;

        % Compute Min Workspace
        [centers_min, ~] = computeObjectWorkspace(nGrasp, nFree, ...
                                    config.unitLength, config.jointLim, config.d_min, config);
        results(idx).centers_min = centers_min;

        % Compute Max Workspace
        [centers_max, ~] = computeObjectWorkspace(nGrasp, nFree, ...
                                    config.unitLength, config.jointLim, d_max_current, config);
        results(idx).centers_max = centers_max;

        % Area
        if size(centers_min, 2) > 2
            k = convhull(centers_min(1,:), centers_min(2,:));
            results(idx).area_min = polyarea(centers_min(1,k), centers_min(2,k));
        else
            results(idx).area_min = 0;
        end

        if size(centers_max, 2) > 2
            k = convhull(centers_max(1,:), centers_max(2,:));
            results(idx).area_max = polyarea(centers_max(1,k), centers_max(2,k));
        else
            results(idx).area_max = 0;
        end
    end
end

% 4. Plotting Functions

function plotGridWorkspaces(results, config, plotType)

    if strcmpi(plotType, 'min')
        figTitle = 'Min Object Diameter Workspace Comparison';
        fileName = 'Fig_Grid_Min_Workspace.pdf';
        getData = @(r) r.centers_min;
        getDiameter = @(r) config.d_min;
    else
        figTitle = 'Max Object Diameter Workspace Comparison';
        fileName = 'Fig_Grid_Max_Workspace.pdf';
        getData = @(r) r.centers_max;
        getDiameter = @(r) r.d_max;
    end

    f = figure('Position', [100, 50, 1200, 900], 'Name', figTitle);

    for idx = 1:config.numConfigs
        subplot(config.n_rows, config.n_cols, idx);
        hold on; grid on; axis equal;

        centers = getData(results(idx));
        diameter = getDiameter(results(idx));
        nGrasp = results(idx).nGraspJoints;

        title(sprintf('n=%d (%.1fmm)', nGrasp, diameter));
        xlabel('X (cm)'); ylabel('Y (cm)');

        if size(centers, 2) > 2
            color = config.colors(idx, :);
            plot(centers(1,:), centers(2,:), '.', 'Color', color, 'MarkerSize', 3);
            k = convhull(centers(1,:), centers(2,:));
            plot(centers(1,k), centers(2,k), 'Color', color, 'LineWidth', 2);
        end

        plot(0, 0, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
    end
    sgtitle(figTitle, 'FontSize', 14, 'FontWeight', 'bold');

    exportVecGraphPDF(f, [0 90], '.', fileName, 'vector');
end

function plotOverlayWorkspaces(results, config)
    % Min Overlay
    f1 = figure('Position', [100, 100, 600, 500], 'Name', 'Min Workspace Overlay');
    hold on; grid on; axis equal;
    title('Min Object Workspace Overlay');
    xlabel('X (cm)'); ylabel('Y (cm)');

    for idx = 1:config.numConfigs
        centers = results(idx).centers_min;
        if size(centers, 2) > 2
            k = convhull(centers(1,:), centers(2,:));
            plot(centers(1,k), centers(2,k), 'Color', config.colors(idx,:), 'LineWidth', 2, ...
                 'DisplayName', sprintf('n=%d', results(idx).nGraspJoints));
        end
    end
    plot(0, 0, 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
    exportVecGraphPDF(f1, [0 90], '.', 'Fig_Overlay_Min.pdf', 'vector');

    % Max Overlay
    f2 = figure('Position', [700, 100, 600, 500], 'Name', 'Max Workspace Overlay');
    hold on; grid on; axis equal;
    title('Max Object Workspace Overlay');
    xlabel('X (cm)'); ylabel('Y (cm)');

    for idx = 1:config.numConfigs
        centers = results(idx).centers_max;
        if size(centers, 2) > 2
            k = convhull(centers(1,:), centers(2,:));
            plot(centers(1,k), centers(2,k), 'Color', config.colors(idx,:), 'LineWidth', 2, ...
                 'DisplayName', sprintf('n=%d', results(idx).nGraspJoints));
        end
    end
    plot(0, 0, 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
    exportVecGraphPDF(f2, [0 90], '.', 'Fig_Overlay_Max.pdf', 'vector');
end

function plotAreaVsJoints(results, config)
    f = figure('Name', 'Workspace Area Analysis', 'Position', [200, 200, 700, 500]);

    areas_min = [results.area_min];
    areas_max = [results.area_max];

    color_min = [0.70, 0.83, 0.61];
    color_max = [0.8, 0.64, 0.8];

    plot(config.graspJointNums, areas_min, '-o', ...
         'Color', color_min, ...
         'LineWidth', 2, ...
         'MarkerSize', 7, ...
         'MarkerFaceColor', color_min, ...
         'MarkerEdgeColor', 'w', ...
         'DisplayName', sprintf('Min Object (%.1fmm)', config.d_min));

    hold on;

    plot(config.graspJointNums, areas_max, '-s', ...
         'Color', color_max, ...
         'LineWidth', 2, ...
         'MarkerSize', 7, ...
         'MarkerFaceColor', color_max, ...
         'MarkerEdgeColor', 'w', ...
         'DisplayName', 'Max Object');

    grid on;
    ax = gca;
    ax.GridAlpha = 0.3;
    ax.LineWidth = 1.0;
    ax.FontSize = 11;

    xlabel('Number of Grasp Joints (n)', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Workspace Area (cm^2)', 'FontSize', 12, 'FontWeight', 'bold');

    title('Impact of Grasping Joint Allocation on Workspace Area', ...
          'FontSize', 14, 'FontWeight', 'bold');

    legend('Location', 'best', 'FontSize', 10, 'Box', 'on');

    % Export
    exportVecGraphPDF(f, [0 90], '.', 'Fig_Area_Analysis_BetterColors.pdf', 'vector');
end

% 5. Kinematics

function [objectCenters, endPositions] = computeObjectWorkspace(nGraspJoints, ...
                                         nFreeJoints, unitLength, jointLim, objectDiameter, config)

    a = config.a;
    b = config.b;
    nstep = config.nstep;
    totalJoints = nGraspJoints + nFreeJoints;

    graspArcLength = nGraspJoints * pi/6;
    theta_mid = graspArcLength / 2;
    r_mid = a * exp(b * theta_mid);

    objectCenterOffset = objectDiameter / 20;  % to cm

    objectCenters = [];
    endPositions = [];

    q = zeros(totalJoints, 1);

    % Kinematic calculations (Forward Bend, Unfold 1, Unfold 2, Symmetric)
    % ... (Standard loops as in original) ...
    % Forward
    for i = 1:nFreeJoints
        for j = 1:nstep
            q(i) = j * jointLim / nstep;
            [endPos, endAngle] = forwardKinematicWithAngle(q, unitLength, nFreeJoints);
            localOffset = objectCenterOffset + r_mid/10;
            objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
            objectCenters = [objectCenters, objectCenter];
            endPositions = [endPositions, endPos/10];
        end
    end
    % Unfold 1
    for i = 1:nFreeJoints
        for j = 1:2*nstep
            q(i) = jointLim - j * jointLim / nstep;
            [endPos, endAngle] = forwardKinematicWithAngle(q, unitLength, nFreeJoints);
            localOffset = objectCenterOffset + r_mid/10;
            objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
            objectCenters = [objectCenters, objectCenter];
            endPositions = [endPositions, endPos/10];
        end
    end
    % Unfold 2
    for i = 1:nFreeJoints
        for j = 1:2*nstep
            q(i) = -jointLim + j * jointLim / nstep;
            [endPos, endAngle] = forwardKinematicWithAngle(q, unitLength, nFreeJoints);
            localOffset = objectCenterOffset + r_mid/10;
            objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
            objectCenters = [objectCenters, objectCenter];
            endPositions = [endPositions, endPos/10];
        end
    end
    % Symmetric
    q1 = zeros(totalJoints, 1);
    for i = 1:nFreeJoints
        for j = 1:nstep
            q1(i) = -j * jointLim / nstep;
            [endPos, endAngle] = forwardKinematicWithAngle(q1, unitLength, nFreeJoints);
            localOffset = objectCenterOffset + r_mid/10;
            objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
            objectCenters = [objectCenters, objectCenter];
            endPositions = [endPositions, endPos/10];
        end
    end
end

function [endPos, endAngle] = forwardKinematicWithAngle(q, unitLength, nfreejoints)
    temp = eye(3);
    for i = 1:nfreejoints
        temp = temp * [cos(q(i)) -sin(q(i)) 0;
                      sin(q(i)) cos(q(i)) 0;
                      0 0 1] * ...
                     [1 0 0;
                      0 1 unitLength(length(unitLength)+1-i);
                      0 0 1];
    end
    endPos = temp(1:2, 3);
    endAngle = atan2(temp(2,1), temp(1,1));
end
function exportOverlay(results,side)
    rows=cell(numel(results),1);
    for i=1:numel(results)
        xy=results(i).(['centers_' side]);
        if size(xy,2)<=2, continue; end
        k=convhull(xy(1,:),xy(2,:));
        rows{i}=[repmat(results(i).nGraspJoints,numel(k),1) xy(:,k)'];
    end
    writetable(array2table(vertcat(rows{:}),'VariableNames',{'n','X_cm','Y_cm'}),...
        ['Overlay_' side '.csv']);
end