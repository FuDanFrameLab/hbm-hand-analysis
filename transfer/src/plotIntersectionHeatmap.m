function plotIntersectionHeatmap()
% Extended Data Fig. 4b. Count feasible grasp joint counts n for each candidate.
% Test size and workspace membership together. Export only states with positive scores.

    fprintf('Transferability heatmaps\n');

    file_im_nn = hbmData('10-nn.xlsx');
    file_im_vv = hbmData('10-vv.xlsx');

    file_ti_pulp = hbmData('50-pulp-new.xlsx');
    file_ti_side = hbmData('50-side-new.xlsx');

    if ~exist(file_im_nn, 'file') && exist(fullfile('force-close space', file_im_nn), 'file')
         file_im_nn = fullfile('force-close space', file_im_nn);
         file_im_vv = fullfile('force-close space', file_im_vv);
    end

    config = OctopusVisualizer.defineParameters();
    config.graspJointNums = 6:21;
    config.numConfigs = length(config.graspJointNums);
    if ~isfield(config, 'd_min'), config.d_min = config.a * (1 + exp(config.b*pi)); end
    octopus_origin = [0, -35.06, 0];

    fprintf('Computing workspace profiles...\n');
    results = precomputeOctopusWorkspaces_Local(config);

    fprintf('Loading candidate data...\n');

    [im_M, im_D] = loadForceClosureData(file_im_nn, file_im_vv);
    [im_pts, im_scores] = calculateRobustness(im_M, im_D, results, config, octopus_origin);

    [ti_M, ti_D] = loadThumbIndexData(file_ti_pulp, file_ti_side);
    [ti_pts, ti_scores] = calculateRobustness(ti_M, ti_D, results, config, octopus_origin);

    if exist('computeRingGraspCentersAndDiameters_relaxed', 'file')
        [c_l, d_l, ~] = computeRingGraspCentersAndDiameters_relaxed();
        [c_b, d_b, ~] = computeRingBendGraspCentersAndDiameters_firstCapture();
        ring_M = [c_l; c_b] + [0, -15, 0];
        ring_D = [d_l; d_b]; ring_D = ring_D(:);
        [ring_pts, ring_scores] = calculateRobustness(ring_M, ring_D, results, config, octopus_origin);
    else
        ring_pts = []; ring_scores = [];
    end

    unified_lims.x = [-80, 80];
    unified_lims.y = [-80, 80];
    unified_lims.z = [-70, 110];

    max_val = config.numConfigs;

    if ~isempty(im_pts)
        plotFinalMap(im_pts, im_scores, max_val, 'Robustness: Index & Middle', 'Heatmap_IM.pdf', 'IM', unified_lims);
    end

    if ~isempty(ti_pts)
        plotFinalMap(ti_pts, ti_scores, max_val, 'Robustness: Thumb & Index', 'Heatmap_TI.pdf', 'TI', unified_lims);
    end

    if ~isempty(ring_pts)
        plotFinalMap(ring_pts, ring_scores, max_val, 'Robustness: Ring Finger', 'Heatmap_Ring.pdf', 'Ring', unified_lims);
    end

    fprintf('Heatmap export complete\n');
end

function plotFinalMap(pts, scores, max_val, title_str, filename, mode, lims)
    f = figure('Units', 'pixels', 'Position', [100, 100, 1200, 900], 'Color', 'w');

    scatter3(pts(:,1), pts(:,2), pts(:,3), 70, scores, 'filled', 'MarkerFaceAlpha', 0.8);
    hold on;

    drawBases_WithSkeleton(mode);

    axis equal;
    grid off;
    box off;

    xlim(lims.x); ylim(lims.y); zlim(lims.z);

    set(gca, 'FontSize', 22);
    xlabel('X (mm)', 'FontSize', 24);
    ylabel('Y (mm)', 'FontSize', 24);
    zlabel('Z (mm)', 'FontSize', 24);

    view(40, 30);
    title(title_str, 'FontSize', 26, 'FontWeight', 'bold');

    colormap(jet(max_val));
    clim([1, max_val]);
    cb = colorbar;
    cb.Label.String = 'Robustness Score (n)';
    cb.FontSize = 18;

    writetable(array2table([pts scores],'VariableNames',{'X_mm','Y_mm','Z_mm','FeasibleCount'}),[filename(1:end-4) '.csv']);
    exportgraphics(f, filename, 'ContentType', 'vector');
    fprintf('Exported %s\n', filename);
end

function drawBases_WithSkeleton(mode)
    pos_O = [0, -35.06, 0];
    pos_M = [0, 0, 0];
    pos_I = [0, 16.5, 0];
    pos_T = [11.25, 26.96, -68.48];
    pos_R = [0, -15, 0];

    c_O = [0.2, 0.2, 0.2];
    c_M = [0.20, 0.65, 0.45];
    c_I = [0.20, 0.45, 0.85];
    c_T = [0.85, 0.33, 0.1];
    c_R = [0.55, 0.3, 0.65];

    s_size = 250;

    switch mode
        case 'IM'
            starred = {'O', 'M', 'I'};
            scatter3(pos_O(1), pos_O(2), pos_O(3), s_size, c_O, 'filled', 'p', 'DisplayName', 'Pinky (O)');
            scatter3(pos_M(1), pos_M(2), pos_M(3), s_size, c_M, 'filled', 'p', 'DisplayName', 'Middle (M)');
            scatter3(pos_I(1), pos_I(2), pos_I(3), s_size, c_I, 'filled', 'p', 'DisplayName', 'Index (I)');
        case 'TI'
            starred = {'O', 'I', 'T'};
            scatter3(pos_O(1), pos_O(2), pos_O(3), s_size, c_O, 'filled', 'p', 'DisplayName', 'Pinky (O)');
            scatter3(pos_I(1), pos_I(2), pos_I(3), s_size, c_I, 'filled', 'p', 'DisplayName', 'Index (I)');
            scatter3(pos_T(1), pos_T(2), pos_T(3), s_size, c_T, 'filled', 'p', 'DisplayName', 'Thumb (T)');
        case 'Ring'
            starred = {'O', 'R'};
            scatter3(pos_O(1), pos_O(2), pos_O(3), s_size, c_O, 'filled', 'p', 'DisplayName', 'Pinky (O)');
            scatter3(pos_R(1), pos_R(2), pos_R(3), s_size, c_R, 'filled', 'p', 'DisplayName', 'Ring (R)');
    end

    OctopusVisualizer.drawMatchedPalmSkeleton(starred);
end

function [v_pts, v_scores] = calculateRobustness(M, D, results, config, origin)
    v_pts = []; v_scores = [];
    if isempty(M), return; end
    raw_s = zeros(size(M, 1), 1);
    for idx = 1:config.numConfigs
        res = results(idx);
        is_size_ok = (D >= config.d_min) & (D <= res.d_max_mm);
        p_idx = find(is_size_ok);
        for k = 1:length(p_idx)
            if OctopusVisualizer.checkInWorkspace(M(p_idx(k),:), origin, res.centers_max_mm, res.RZ_profile_mm)
                raw_s(p_idx(k)) = raw_s(p_idx(k)) + 1;
            end
        end
    end
    mask = raw_s > 0;
    v_pts = M(mask, :); v_scores = raw_s(mask);
end

function [all_M, all_L] = loadForceClosureData(f1, f2)
    [m1, f1_1, f2_1] = readFile(f1); [m2, f1_2, f2_2] = readFile(f2);
    all_M = [m1; m2];
    if isempty(all_M), all_L = []; return; end
    all_L = vecnorm([f1_1; f1_2] - [f2_1; f2_2], 2, 2);
end

function [M, D] = loadThumbIndexData(f_pulp, f_side), [M, D] = loadForceClosureData(f_pulp, f_side); end

function [m, f1, f2] = readFile(filename)
    m=[]; f1=[]; f2=[];
    if ~exist(filename, 'file'), return; end
    try
        T = readtable(filename, 'VariableNamingRule', 'preserve');
        data = table2array(T);
        m = data(:, 2:4); f1 = data(:, 5:7); f2 = data(:, 8:10);
    catch ME, rethrow(ME); end
end

function results = precomputeOctopusWorkspaces_Local(config)
    results = repmat(struct('n',0,'d_max_mm',0,'RZ_profile_mm',[],'centers_max_mm',[]), 1, config.numConfigs);
    for idx = 1:config.numConfigs
        nG = config.graspJointNums(idx);
        theta_n = nG * (pi/6);
        L_i = config.a * sqrt(config.b^2 + 1) / config.b * (exp(config.b * theta_n) - 1);
        d_max = 2 * L_i / pi;
        [R, Z] = OctopusVisualizer.generateRZProfile(nG, config.njoints-nG, config, d_max);
        results(idx).n = nG; results(idx).d_max_mm = d_max;
        results(idx).RZ_profile_mm = [R; Z];
        if isempty(R), Rm=0; Zmin=0; Zmax=0; else, Rm = max(abs(R)); Zmin = min(Z); Zmax = max(Z); end
        results(idx).centers_max_mm = [Rm+1, -Rm-1; Zmin-1, Zmax+1];
    end
end