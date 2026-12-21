function ringFingerWorkspace_octopus()
% Extended Data Fig. 4a. Combine ring-finger lock and bend candidates in the palm frame.
% A feasible joint count requires at least one state meeting both size and position constraints.

    fprintf('Fixed-hook workspace analysis\n');

    config = OctopusVisualizer.defineParameters();
    config.d_min = config.a * (1 + exp(config.b*pi));

    octopus_origin = [0, -35.06, 0];
    finger_base_offset = [0, -15, 0];

    fprintf('Precomputing little-finger workspaces for n=6 to 22...\n');
    results = precomputeOctopusWorkspaces_Fixed(config);

    [centers_lock, D_lock, ~] = computeRingGraspCentersAndDiameters_relaxed();
    [centers_bend, D_bend, ~] = computeRingBendGraspCentersAndDiameters_firstCapture();
    centers_all = [centers_lock; centers_bend];
    D_all       = [D_lock;       D_bend];

    all_M_global = centers_all + finger_base_offset;

    fprintf('\nTransfer diagnostics\n');
    fprintf('%-4s | %-10s | %-10s | %-10s | %-10s | %-20s | %s\n', ...
            'n', 'd_max(mm)', 'Spatial', 'Size', 'Both', 'Diameter range (mm)', 'Status');
    fprintf('------------------------------------------------------------------------------------------------\n');

    n_min = NaN; n_max = NaN;
    valid_n_list = [];
    all_valid_D = [];

    for idx = 1:length(results)
        res = results(idx);

        inW = arrayfun(@(i) OctopusVisualizer.checkInWorkspace(all_M_global(i,:), ...
          octopus_origin, res.centers_max_mm, res.RZ_profile_mm), 1:size(all_M_global,1))';

        is_size_ok = (D_all >= config.d_min) & (D_all <= res.d_max_mm);

        count_space = sum(inW);
        count_size  = sum(is_size_ok);

        valid_mask = inW & is_size_ok;
        count_both = sum(valid_mask);

        if count_both > 0
            current_valid_D = D_all(valid_mask);
            range_str = sprintf('[%.2f, %.2f]', min(current_valid_D), max(current_valid_D));

            valid_n_list = [valid_n_list, res.n];
            all_valid_D = [all_valid_D; current_valid_D];
            reason = '[OK]';
        else
            range_str = '-';
            if count_space > 0 && count_size == 0
                reason = 'Size mismatch';
            elseif count_space == 0 && count_size > 0
                reason = 'Out of reach';
            elseif count_space == 0 && count_size == 0
                reason = 'Neither condition';
            else
                reason = 'Empty intersection';
            end
        end

        fprintf('%-4d | %-10.2f | %-10d | %-10d | %-10d | %-20s | %s\n', ...
                res.n, res.d_max_mm, count_space, count_size, count_both, range_str, reason);
    end

    if ~isempty(valid_n_list)
        n_min = min(valid_n_list);
        n_max = max(valid_n_list);
        final_D_min = ceil(min(all_valid_D));
        final_D_max = floor(max(all_valid_D));
    else
        final_D_min = 0; final_D_max = 0;
    end

    fprintf('------------------------------------------------------------------------------------------------\n');
    fprintf('Feasible range n = [%d, %d], D = [%.2f, %.2f] mm\n', ...
            n_min, n_max, final_D_min, final_D_max);

    if ~isnan(n_min)
        plotFinalModularAnalysis(config, results, all_M_global, D_all, ...
                                 final_D_min, final_D_max, n_min, n_max, octopus_origin);
    end
end

function results = precomputeOctopusWorkspaces_Fixed(config)
    results = repmat(struct('n',0,'d_max_mm',0,'RZ_profile_mm',[],'centers_max_mm',[]), 1, config.numConfigs);
    for idx = 1:config.numConfigs
        nG = config.graspJointNums(idx);
        nF = config.njoints - nG;
        theta_n = nG * config.jointLim;
        L_inner = config.a * sqrt(config.b^2 + 1) / config.b * (exp(config.b * theta_n) - 1);
        d_max = 2 * L_inner / pi;
        results(idx).n = nG;
        results(idx).d_max_mm = d_max;
        [R, Z] = OctopusVisualizer.generateRZProfile(nG, nF, config, d_max);
        if isempty(R) && nG == 22, R = 0; Z = (d_max/20) * 10; end
        results(idx).RZ_profile_mm = [R; Z];
        R_max = max(abs(R)); Z_min = min(Z); Z_max = max(Z);
        if length(R) <= 1, R_max = R_max + 2; Z_min = Z_min - 2; Z_max = Z_max + 2; end
        results(idx).centers_max_mm = [R_max, -R_max, R_max, -R_max; Z_min, Z_min, Z_max, Z_max];
    end
end

function plotFinalModularAnalysis(config, results, all_M, all_D, D_show_min, D_show_max, n_min, n_max, origin)
    f = figure('Color', 'w', 'Name', 'Ring-Octopus Intersection Analysis', ...
    'Units', 'pixels', 'Position', [100, 100, 1200, 900]);
    hold on; axis equal; grid on; view(35, 30);
    xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
%     xlim([-160, 160]); ylim([-200, 130]); zlim([-100, 170]);
    xlim([-120, 120]);ylim([-120, 120]);zlim( [-70, 110])
    res_min = results([results.n] == n_min);
    res_max = results([results.n] == n_max);

%     OctopusVisualizer.drawSurface(origin, res_min.RZ_profile_mm, [0.8 0.95 0.95], 0.4, sprintf('W(n=%d)', n_min));
    OctopusVisualizer.drawSurface(origin, res_max.RZ_profile_mm, [0.95 0.85 0.95], 0.4, sprintf('W(n=%d)', n_max));

    [idx_G, idx_Y, idx_R] = OctopusVisualizer.classifyPoints(all_M, all_D, origin, res_min, res_max);

    if ~isfield(config, 'd_min'), config.d_min = 33.8; end
    too_small = all_D < config.d_min;

    idx_R = idx_R | too_small;
    idx_G = idx_G & ~too_small;
    idx_Y = idx_Y & ~too_small;
    exportStates('Hook',all_M,all_D,n_min,n_max,idx_G,idx_Y,idx_R);

    alpha_R = 0.3;

    scatter3(all_M(idx_R,1), all_M(idx_R,2), all_M(idx_R,3), 65, [0.74 0.74 0.74], 'filled', ...
        'DisplayName', 'Not Transferable', ...
        'MarkerFaceAlpha', alpha_R, 'MarkerEdgeAlpha', alpha_R);
    scatter3(all_M(idx_Y,1), all_M(idx_Y,2), all_M(idx_Y,3), 65, [0.98 0.92 0.8], 'filled',  'DisplayName', 'Marginal');
    scatter3(all_M(idx_G,1), all_M(idx_G,2), all_M(idx_G,3), 75, [0.6 0.98 0.6], 'filled',  'DisplayName', 'Strong Transferable');
    starred = {'O', 'R'};
    OctopusVisualizer.drawMatchedPalmSkeleton(starred);
    scatter3(origin(1), origin(2), origin(3), 250, [0.20 0.20 0.20], 'filled', 'Marker', 'p', 'DisplayName', 'O');
    scatter3(0, -15, 0, 250, [0.55 0.30 0.65], 'filled', 'Marker', 'p', 'DisplayName', 'R');
    set(gca, 'FontSize', 22);

    ax = gca;
    ax.XLabel.FontSize = 24;
    ax.YLabel.FontSize = 24;
    ax.ZLabel.FontSize =24;
    title(sprintf('Transferable Range: [%d, %d] mm', D_show_min, D_show_max));
    legend('Location', 'northeastoutside');
    grid off;
    view(40,30);
    fileName = sprintf('Hook.pdf');
    exportVecGraphPDF(f, [20, 15], '.', fileName, 'vector');
end