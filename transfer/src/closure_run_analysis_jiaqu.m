function closure_run_analysis_jiaqu()
% Extended Data Fig. 4a. Classify scissor-grip candidates from two force-closure tables.
% Candidate diameter is the distance between contacts in millimetres.

    fprintf('Scissor-grip workspace analysis\n');

    config = OctopusVisualizer.defineParameters();
    if ~isfield(config, 'd_min')
        config.d_min = config.a * (1 + exp(config.b*pi));
    end
    octopus_origin = [0, -35.06, 0];

    fprintf('Computing workspace profiles...\n');
    results = precomputeAllWorkspaces(config);

    f_nn = hbmData('10-nn.xlsx');
    f_vv = hbmData('10-vv.xlsx');

    if ~exist(f_nn, 'file') && exist(fullfile('force-close space', f_nn), 'file')
         f_nn = fullfile('force-close space', f_nn);
         f_vv = fullfile('force-close space', f_vv);
    end

    fprintf('Reading force-closure candidates from %s\n', f_nn);
    [all_M, all_L] = loadForceClosureData(f_nn, f_vv);

    if isempty(all_M)
        fprintf('No candidates found. Check input paths.\n');
        return;
    end
    fprintf('Loaded %d candidates.\n', length(all_L));

    [n_min, n_max, valid_L_total] = analyzeTransferability(results, all_M, all_L, octopus_origin, config.d_min);

    if ~isnan(n_min) && ~isempty(valid_L_total)
        Final_D_min = min(valid_L_total);
        Final_D_max = max(valid_L_total);

        fprintf('Feasible range n=[%d, %d], D=[%.2f, %.2f] mm\n', ...
            n_min, n_max, Final_D_min, Final_D_max);

        plotFinalAnalysis_Strict(config, results, all_M, all_L, n_min, n_max, octopus_origin, Final_D_min, Final_D_max);
    else
        fprintf('No feasible transfer configuration found.\n');
    end
end

function [n_min, n_max, valid_L_total] = analyzeTransferability(results, all_M, all_L, origin, d_min_oct)
    valid_n = [];
    valid_L_total = [];

    fprintf('\nTransfer diagnostics\n');
    fprintf('%-4s | %-10s | %-10s | %-10s | %-10s | %-20s | %s\n', ...
            'n', 'd_max(mm)', 'Spatial', 'Size', 'Both', 'Diameter range (mm)', 'Status');
    fprintf('------------------------------------------------------------------------------------------------\n');

    for idx = 1:length(results)
        res = results(idx);

        in_space = false(size(all_M, 1), 1);
        for k = 1:size(all_M, 1)
            in_space(k) = OctopusVisualizer.checkInWorkspace(all_M(k,:), origin, res.centers_max_mm, res.RZ_profile_mm);
        end

        is_size_ok = (all_L >= d_min_oct) & (all_L <= res.d_max_mm);

        valid_mask = in_space & is_size_ok;

        count_space = sum(in_space);
        count_size  = sum(is_size_ok);
        count_both  = sum(valid_mask);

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

    fprintf('------------------------------------------------------------------------------------------------\n');

    if isempty(valid_n)
        n_min=NaN; n_max=NaN;
    else
        n_min=min(valid_n); n_max=max(valid_n);
    end
end

function plotFinalAnalysis_Strict(config, results, all_M, all_L, n_min, n_max, origin, D_min_show, D_max_show)
    f = figure('Color', 'w', 'Name', 'Combined Transferable Workspace', ...
    'Units', 'pixels', 'Position', [100, 100, 1200, 900]);
    hold on; axis equal; grid on;
    xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
%     xlim([-160, 160]); ylim([-200, 130]); zlim([-100, 170]);
    xlim([-120, 120]);ylim([-120, 120]);zlim( [-70, 110])

    res_min = results(config.graspJointNums == n_min);
    res_max = results(config.graspJointNums == n_max);

%     OctopusVisualizer.drawSurface(origin, res_min.RZ_profile_mm, [0.8 0.95 0.95], 0.4, sprintf('W(n=%d)', n_min));
    OctopusVisualizer.drawSurface(origin, res_max.RZ_profile_mm, [0.95 0.85 0.95], 0.4, sprintf('W(n=%d)', n_max));

    [idx_G, idx_Y, idx_R] = OctopusVisualizer.classifyPoints(all_M, all_L, origin, res_min, res_max);

    too_small = all_L < config.d_min;
    idx_R = idx_R | too_small;
    idx_G = idx_G & ~too_small;
    idx_Y = idx_Y & ~too_small;
    exportStates('Scissor',all_M,all_L,n_min,n_max,idx_G,idx_Y,idx_R);

    alpha_R = 0.3;

    scatter3(all_M(idx_R,1), all_M(idx_R,2), all_M(idx_R,3), 65, [0.74 0.74 0.74], 'filled', ...
        'DisplayName', 'Not Transferable', ...
        'MarkerFaceAlpha', alpha_R, 'MarkerEdgeAlpha', alpha_R);
    scatter3(all_M(idx_Y,1), all_M(idx_Y,2), all_M(idx_Y,3), 65, [0.98 0.92 0.8], 'filled', ...
        'DisplayName', 'Marginal');
    scatter3(all_M(idx_G,1), all_M(idx_G,2), all_M(idx_G,3), 75, [0.6 0.98 0.6], 'filled', ...
        'DisplayName', 'Strong Transferable');
    starred = {'O', 'M', 'I'};
    OctopusVisualizer.drawMatchedPalmSkeleton(starred);
    set(gca, 'FontSize', 22);

    ax = gca;
    ax.XLabel.FontSize = 24;
    ax.YLabel.FontSize = 24;
    ax.ZLabel.FontSize =24;
    pos_M = [0, 0, 0];
    pos_I = [0, 16.5, 0];

    c_O = [0.20, 0.20, 0.20];
    c_M = [0.20, 0.65, 0.45];
    c_I = [0.20, 0.45, 0.85];

    scatter3(origin(1), origin(2), origin(3), 250, c_O, 'filled', 'Marker', 'p', 'DisplayName', 'O');
    scatter3(pos_M(1), pos_M(2), pos_M(3), 250, c_M, 'filled', 'Marker', 'p', 'DisplayName', 'M');
    scatter3(pos_I(1), pos_I(2), pos_I(3), 250, c_I, 'filled', 'Marker', 'p', 'DisplayName', 'I');

    legend('Location', 'northeastoutside');
    title(sprintf('Transferable Range: [%.2f, %.2f] mm', D_min_show, D_max_show));

    grid off;
    view(40,30);

    fileName = sprintf('Scissor.pdf');
    exportVecGraphPDF(f, [20, 15], '.', fileName, 'vector');
end

function [all_M, all_L] = loadForceClosureData(f1, f2)
    [m1, f1_1, f2_1] = readFile(f1);
    [m2, f1_2, f2_2] = readFile(f2);

    all_M = [m1; m2];
    finger1 = [f1_1; f1_2];
    finger2 = [f2_1; f2_2];

    if isempty(all_M)
        all_L = [];
    else
        all_L = vecnorm(finger1 - finger2, 2, 2);
    end
end

function [m, f1, f2] = readFile(filename)
    m=[]; f1=[]; f2=[];
    if ~exist(filename, 'file'), return; end
    try
        opts = detectImportOptions(filename);
        opts.VariableNamingRule = 'preserve';
        T = readtable(filename, opts);
        data = table2array(T);
        m  = data(:, 2:4);
        f1 = data(:, 5:7);
        f2 = data(:, 8:10);
    catch
        try
            data = readmatrix(filename);
            m  = data(:, 2:4);
            f1 = data(:, 5:7);
            f2 = data(:, 8:10);
        catch
        end
    end
end

function results = precomputeAllWorkspaces(config)
    results = repmat(struct('n',0,'d_max_mm',0,'RZ_profile_mm',[],'centers_max_mm',[]), 1, config.numConfigs);
    for idx = 1:config.numConfigs
        nG = config.graspJointNums(idx);
        theta_n = nG * config.jointLim;
        d_max = 2 * (config.a * sqrt(config.b^2+1)/config.b * (exp(config.b*theta_n)-1)) / pi;
        results(idx).n = nG; results(idx).d_max_mm = d_max;
        [R, Z] = OctopusVisualizer.generateRZProfile(nG, config.njoints-nG, config, d_max);
        results(idx).RZ_profile_mm = [R; Z];
        if isempty(R), R_max=0; Z_min=0; Z_max=0; else, R_max = max(abs(R)); Z_min = min(Z); Z_max = max(Z); end
        results(idx).centers_max_mm = [R_max, -R_max, R_max, -R_max; Z_min, Z_min, Z_max, Z_max];
    end
end