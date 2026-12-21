function plotCombinedTransferableWorkspaces_true()
% Extended Data Fig. 4a. Combine thumb-index pulp and side contacts for pinch.
% Classify positions using the profiles at the two feasible endpoint joint counts.

    fprintf('Pinch workspace analysis\n');

    config = OctopusVisualizer.defineParameters();
    if ~isfield(config, 'd_min')
        config.d_min = config.a * (1 + exp(config.b*pi));
    end

    results = precomputeAllWorkspaces(config);

    f_pulp = hbmData('50-pulp-new.xlsx');
    f_side = hbmData('50-side-new.xlsx');

    if ~exist(f_pulp, 'file') && exist(fullfile('force-close space', 'force-close space', f_pulp), 'file')
         f_pulp = fullfile('force-close space', 'force-close space', f_pulp);
         f_side = fullfile('force-close space', 'force-close space', f_side);
    end

    [all_M, thumb_raw, index_raw] = readAndCombineData(f_pulp, f_side, 2:4, 5:7, 8:10);

    if isempty(all_M), fprintf('No data loaded. Check input paths.\n'); return; end

    all_L = vecnorm(thumb_raw - index_raw, 2, 2);

    octopus_origin = [0, -35.06, 0];

    [n_min, n_max, valid_L] = analyzeTransferability(results, all_M, all_L, octopus_origin, config.d_min);

    if isnan(n_min)
        fprintf('No feasible transfer range found.\n');
        return;
    end

    if ~isempty(valid_L)
        D_show_min = min(valid_L);
        D_show_max = max(valid_L);
    else
        D_show_min = 0; D_show_max = 0;
    end

    f = figure('Color', 'w', 'Name', 'Combined Transferable Workspace', ...
    'Units', 'pixels', 'Position', [100, 100, 1200, 900]);
    hold on; axis equal; grid on;
    xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
%     xlim([-160, 160]); ylim([-200, 130]); zlim([-100, 170]);
    xlim([-120, 120]);ylim([-120, 120]);zlim( [-70, 110])
    res_min = results(config.graspJointNums == n_min);
    res_max = results(config.graspJointNums == n_max);

%     OctopusVisualizer.drawSurface(octopus_origin, res_min.RZ_profile_mm, [0.8 0.95 0.95], 0.4, sprintf('W(n=%d)', n_min));
    OctopusVisualizer.drawSurface(octopus_origin, res_max.RZ_profile_mm, [0.95 0.85 0.95], 0.4, sprintf('W(n=%d)', n_max));

    [idx_G, idx_Y, idx_R] = OctopusVisualizer.classifyPoints(all_M, all_L, octopus_origin, res_min, res_max);

    too_small = all_L < config.d_min;
    idx_R = idx_R | too_small;
    idx_G = idx_G & ~too_small;
    idx_Y = idx_Y & ~too_small;
    exportStates('Pinch',all_M,all_L,n_min,n_max,idx_G,idx_Y,idx_R);

    alpha_R = 0.3;

    scatter3(all_M(idx_R,1), all_M(idx_R,2), all_M(idx_R,3), 65, [0.74 0.74 0.74], 'filled', ...
        'DisplayName', 'Not Transferable', ...
        'MarkerFaceAlpha', alpha_R, 'MarkerEdgeAlpha', alpha_R);
    scatter3(all_M(idx_Y,1), all_M(idx_Y,2), all_M(idx_Y,3), 65, [0.98 0.92 0.8], 'filled',  'DisplayName', 'Marginal');
    scatter3(all_M(idx_G,1), all_M(idx_G,2), all_M(idx_G,3), 75, [0.6 0.98 0.6], 'filled',  'DisplayName', 'Strong Transferable');
    starred = {'O', 'I', 'T'};
    OctopusVisualizer.drawMatchedPalmSkeleton(starred);
    scatter3(octopus_origin(1), octopus_origin(2), octopus_origin(3), 250, [0.20 0.20 0.20], 'filled', 'Marker',  'p', 'DisplayName', 'O');
    scatter3(0, 16.5, 0, 250,  [0.20 0.45 0.85], 'filled', 'Marker', 'p', 'DisplayName', 'I');
    scatter3(11.25, 26.96, -68.48, 250,[0.85 0.33 0.10], 'filled', 'Marker', 'p', 'DisplayName', 'T');
    legend('Location', 'northeastoutside');
    title(sprintf('Transferable Range: [%.2f, %.2f] mm', D_show_min, D_show_max));
    set(gca, 'FontSize', 22);

    ax = gca;
    ax.XLabel.FontSize = 24;
    ax.YLabel.FontSize = 24;
    ax.ZLabel.FontSize =24;
    grid off;
    view(40,30);
    fileName = sprintf('Pinch.pdf');
    exportVecGraphPDF(f,  [20, 15], '.', fileName, 'vector');
end

function [combined_M, combined_thumb, combined_index] = readAndCombineData(filename_pulp, filename_side, m_cols, thumb_cols, index_cols)
    [pulp_M, pulp_thumb, pulp_index] = readForceClosurePoints(filename_pulp, m_cols, thumb_cols, index_cols);
    [side_M, side_thumb, side_index] = readForceClosurePoints(filename_side, m_cols, thumb_cols, index_cols);
    combined_M = [pulp_M; side_M];
    combined_thumb = [pulp_thumb; side_thumb];
    combined_index = [pulp_index; side_index];
end

function [mid, thumb, index] = readForceClosurePoints(filename, col_m, col_t, col_i)
    mid = []; thumb = []; index = [];
    if ~exist(filename, 'file'), return; end
    try
        opts = detectImportOptions(filename); opts.VariableNamingRule = 'preserve';
        data = readtable(filename, opts);

        mid = table2array(data(:, col_m));
        thumb = table2array(data(:, col_t));
        index = table2array(data(:, col_i));

        mid = double(mid); thumb = double(thumb); index = double(index);
    catch ME
        fprintf('Error reading %s: %s\n', filename, ME.message);
    end
end

function results = precomputeAllWorkspaces(config)
    results = repmat(struct('n',0,'d_max_mm',0,'RZ_profile_mm',[],'centers_max_mm',[]), 1, config.numConfigs);
    for idx = 1:config.numConfigs
        nG = config.graspJointNums(idx);
        theta_n = nG * config.jointLim;
        L_inner = config.a * sqrt(config.b^2 + 1) / config.b * (exp(config.b * theta_n) - 1);
        d_max = 2 * L_inner / pi;
        results(idx).n = nG; results(idx).d_max_mm = d_max;
        [R, Z] = OctopusVisualizer.generateRZProfile(nG, config.njoints - nG, config, d_max);
        results(idx).RZ_profile_mm = [R; Z];
        R_max = max(abs(R)); Z_min = min(Z); Z_max = max(Z);
        if length(R)==1, R_max=R_max+1; Z_min=Z_min-1; Z_max=Z_max+1; end
        results(idx).centers_max_mm = [R_max, -R_max, R_max, -R_max; Z_min, Z_min, Z_max, Z_max];
    end
end

function [n_min, n_max, valid_L_total] = analyzeTransferability(results, all_M, all_L, origin, d_min_oct)
    valid_n = [];
    valid_L_total = [];

    fprintf('\nTransfer diagnostics by grasp joint count\n');
    fprintf('%-4s | %-10s | %-10s | %-10s | %-10s | %-20s | %s\n', ...
            'n', 'd_max(mm)', 'Spatial', 'Size', 'Both', 'Diameter range (mm)', 'Status');
    fprintf('------------------------------------------------------------------------------------------------\n');

    diffs = all_M - origin;
    dists_R = sqrt(diffs(:,1).^2 + diffs(:,2).^2);
    dists_Z = diffs(:,3);

    for idx = 1:length(results)
        res = results(idx);

        R_max = res.centers_max_mm(1,1);
        Z_min = res.centers_max_mm(2,1);
        Z_max = res.centers_max_mm(2,3);

        in_space = false(size(all_M, 1), 1);
        for k = 1:size(all_M, 1)
            in_space(k) = OctopusVisualizer.checkInWorkspace(all_M(k,:), origin, res.centers_max_mm, res.RZ_profile_mm);
        end

        is_size_ok = (all_L >= d_min_oct) & (all_L <= res.d_max_mm);

        valid_mask = in_space & is_size_ok;

        count_space = sum(in_space);
        count_size = sum(is_size_ok);
        count_both = sum(valid_mask);

        range_str = '-';
        reason = '';

        if count_both > 0
            valid_subset = all_L(valid_mask);
            range_str = sprintf('[%.2f, %.2f]', min(valid_subset), max(valid_subset));
            reason = '[OK]';

            valid_n = [valid_n, res.n];
            valid_L_total = [valid_L_total; valid_subset];
        else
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

    if isempty(valid_n)
        n_min=NaN; n_max=NaN;
    else
        n_min=min(valid_n); n_max=max(valid_n);
    end

    fprintf('------------------------------------------------------------------------------------------------\n');
    if ~isnan(n_min)
        fprintf('Feasible range n = [%d, %d]\n', n_min, n_max);
    end
end

