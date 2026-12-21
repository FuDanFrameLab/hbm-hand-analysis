function result = plotThumbIndexDiameterCapability_FINAL(outputFolder)
% Fig. 4a. Evaluate pinch force-closure states in diameter bins.
% Compute spatial compatibility and residual volume over admissible little-finger profiles.
% Report receiver capability G, transfer factor L and their product H.
% plotThumbIndexDiameterCapability_FINAL
%   G(D)  : Receiver force-closure configuration redundancy
%           G(D) = N_FC(D) / max_D N_FC(D)
%   L_P(D): Spatial transfer compatibility
%           L_P(D) = N_T(D) / N_FC(D)
%   L_V(D): Residual transfer mobility
%           L_V(D) = V_L(D) / max_D V_L(D)
%           V_L(D) = Vol( union_{n: D <= d_max(n)} W_n )
%   L(D)  : Combined little-finger transfer factor
%           L(D) = L_P(D) * L_V(D)
%   H(D)  : Overall theoretical handoff capability
%           H(D) = G(D) * L(D)
%                = G(D) * L_P(D) * L_V(D)


%   OctopusVisualizer.m
%   data/50-pulp-new.xlsx
%   data/50-side-new.xlsx

    if nargin < 1 || isempty(outputFolder)
        outputFolder = '.';
    end

    if ~exist(outputFolder,'dir')
        mkdir(outputFolder);
    end

    fprintf('============================================================\n');
    fprintf('Twist-to-Pinch transferability by diameter\n');
    fprintf('============================================================\n');

    cfg.D_targets_mm = [10 20 30 40 50];

    [successTable,expRate] = hbmSuccess(cfg.D_targets_mm,'Pinch');
    cfg.experimentalSuccessRate_pct = expRate';

    cfg.fontName = 'Arial';
    cfg.fontSizeTick = 12;
    cfg.fontSizeLabel = 14;
    cfg.fontSizeTitle = 14;
    cfg.fontSizeLegend = 10;
    cfg.axisLineWidth = 0.8;
    cfg.lineWidthMain = 1.8;
    cfg.lineWidthAux = 1.6;
    cfg.lineWidthH = 2.2;
    cfg.markerSize = 6.5;
    cfg.barWidth = 0.52;
    cfg.barFaceAlpha = 0.38;
    cfg.figurePosition = [100,80,1180,700];
    cfg.colorOctopus = [0.20, 0.20, 0.20];
    cfg.colorMiddle  = [0.20, 0.65, 0.45];
    cfg.colorIndex   = [0.20, 0.45, 0.85];
    cfg.colorThumb   = [0.85, 0.33, 0.10];
    cfg.colorRing    = [0.55, 0.30, 0.65];
    cfg.colorBlack   = [0.10, 0.10, 0.10];
    cfg.fillGreen    = [0.85, 0.95, 0.85];
    cfg.fillPurple   = [0.95, 0.85, 0.95];
    cfg.fillBeige    = [0.98, 0.95, 0.85];
    cfg.fillOrange   = [0.98, 0.92, 0.80];
    cfg.gridColor    = [0.88, 0.88, 0.88];
    cfg.axisColor    = [0.15, 0.15, 0.15];

    cfg.colorG = [0.20, 0.45, 0.85];   % G: Blue
    cfg.colorL = [0.20, 0.65, 0.45];   % L: Teal Green
    cfg.colorH = [0.85, 0.33, 0.10];   % H: Reddish Orange

    cfg.FC_halfWindow_mm = 0.5;

    cfg.dr_mm = 0.5;
    cfg.dz_mm = 0.5;

    cfg.f_pulp = hbmData('50-pulp-new.xlsx');
    cfg.f_side = hbmData('50-side-new.xlsx');

    cfg.octopus_origin_mm = [0, -35.06, 0];

    config = OctopusVisualizer.defineParameters();

    if ~isfield(config,'d_min') || isempty(config.d_min)
        config.d_min = config.a * (1 + exp(config.b*pi));
    end

    results = precomputeAllWorkspaces_local(config);

    fprintf('Little-finger d_min = %.3f mm\n', config.d_min);
    fprintf('Little-finger d_max range = %.3f to %.3f mm\n', ...
        min([results.d_max_mm]), max([results.d_max_mm]));

    f_pulp = cfg.f_pulp;
    f_side = cfg.f_side;

    if ~exist(f_pulp,'file') && ...
       exist(fullfile('force-close space','force-close space',f_pulp),'file')

        f_pulp = fullfile('force-close space','force-close space',f_pulp);
        f_side = fullfile('force-close space','force-close space',f_side);
    end

    [all_M,thumb_raw,index_raw] = ...
        readAndCombineData_local(f_pulp,f_side,2:4,5:7,8:10);

    if isempty(all_M)
        error('No thumb-index force-closure data found. Check the workbook paths.');
    end

    all_L = vecnorm(thumb_raw-index_raw,2,2);

    finiteMask = all(isfinite(all_M),2) & isfinite(all_L);
    all_M = double(all_M(finiteMask,:));
    all_L = double(all_L(finiteMask));

    fprintf('Thumb-index force-closure samples: %d\n',numel(all_L));
    fprintf('Force-closure diameter range: %.2f to %.2f mm\n', ...
        min(all_L),max(all_L));

    [gridR,gridZ,RR,ZZ] = buildCommonRZGrid(results,cfg.dr_mm,cfg.dz_mm);

    fprintf('R-Z integration grid: %d x %d = %d points\n', ...
        numel(gridR),numel(gridZ),numel(RR));
    fprintf('Integration resolution: dr = %.2f mm, dz = %.2f mm\n', ...
        cfg.dr_mm,cfg.dz_mm);

    Dtargets = cfg.D_targets_mm(:);
    nD = numel(Dtargets);

    N_FC = zeros(nD,1);
    N_T  = zeros(nD,1);
    L_P  = zeros(nD,1);       % spatial compatibility

    V_L_mm3 = zeros(nD,1);
    admissibleNCount = zeros(nD,1);
    admissibleNList = strings(nD,1);

    fprintf('====================================================================================================');
    fprintf('D(mm) | N_FC | N_T | L_P=N_T/N_FC | admissible n | Little-finger union volume (cm^3)');
    fprintf('----------------------------------------------------------------------------------------------------');

    for iD = 1:nD

        D = Dtargets(iD);

        fcMask = abs(all_L-D) <= cfg.FC_halfWindow_mm;
        N_FC(iD) = sum(fcMask);

        admissible = ...
            (D >= config.d_min) & ...
            ([results.d_max_mm]' >= D);

        idsN = find(admissible);
        admissibleNCount(iD) = numel(idsN);

        if isempty(idsN)

            admissibleNList(iD) = "";
            V_L_mm3(iD) = 0;

        else

            nVals = [results(idsN).n];
            admissibleNList(iD) = strjoin(string(nVals),'|');

            unionMask = false(size(RR));

            for jj = 1:numel(idsN)

                res = results(idsN(jj));

                maskN = profileMaskOnGrid( ...
                    res.RZ_profile_mm,RR,ZZ);

                unionMask = unionMask | maskN;
            end

            % dV = 2*pi*r dr dz
            V_L_mm3(iD) = sum( ...
                2*pi*RR(unionMask), ...
                'omitnan') * cfg.dr_mm * cfg.dz_mm;
        end

        %      transferable_i = exists n such that
        %          all_L(i) <= d_max(n)
        %          AND M_i in W_n

        if N_FC(iD) > 0

            M_D = all_M(fcMask,:);
            size_D = all_L(fcMask);

            transferableMask = false(N_FC(iD),1);

            for jj = 1:numel(results)

                res = results(jj);

                sizeOK = ...
                    (size_D >= config.d_min) & ...
                    (size_D <= res.d_max_mm);

                idsCheck = find(sizeOK & ~transferableMask);

                for kk = 1:numel(idsCheck)

                    k = idsCheck(kk);

                    transferableMask(k) = ...
                        OctopusVisualizer.checkInWorkspace( ...
                            M_D(k,:), ...
                            cfg.octopus_origin_mm, ...
                            res.centers_max_mm, ...
                            res.RZ_profile_mm);
                end

                if all(transferableMask)
                    break;
                end
            end

            N_T(iD) = sum(transferableMask);
            L_P(iD) = N_T(iD) / N_FC(iD);

        else

            N_T(iD) = 0;
            L_P(iD) = 0;
        end

        fprintf('%5.0f | %4d | %3d | %12.3f | %12s | %31.3f', ...
            D, ...
            N_FC(iD), ...
            N_T(iD), ...
            L_P(iD), ...
            char(admissibleNList(iD)), ...
            V_L_mm3(iD)/1000);
    end

    fprintf('====================================================================================================');

    G = normalizeByMaximum(N_FC);

    % L_P = N_T / N_FC

    L_V = normalizeByMaximum(V_L_mm3);

    L = L_P .* L_V;

    H = G .* L;



    summary = table( ...
        Dtargets, ...
        N_FC, ...
        N_T, ...
        G, ...
        L_P, ...
        admissibleNCount, ...
        admissibleNList, ...
        V_L_mm3, ...
        V_L_mm3/1000, ...
        L_V, ...
        L, ...
        H, ...
        successTable.SuccessCount, ...
        successTable.TotalTrials, ...
        successTable.SuccessRate_pct, ...
        'VariableNames',{ ...
        'Diameter_mm', ...
        'ForceClosureStateCount', ...
        'TransferableStateCount', ...
        'G_ForceClosureRedundancy', ...
        'LP_SpatialCompatibility', ...
        'AdmissibleNCount', ...
        'AdmissibleNList', ...
        'LittleFingerUnionVolume_mm3', ...
        'LittleFingerUnionVolume_cm3', ...
        'LV_ResidualTransferMobility', ...
        'L_CombinedTransferFactor', ...
        'H_CombinedCapability', ...
        'ExperimentalSuccessCount', ...
        'ExperimentalTotalTrials', ...
        'ExperimentalSuccessRate_pct'});

    fprintf('========================================================================================================================');
    fprintf('D | N_FC | N_T |   G   |  L_P  | V_L(cm^3) |  L_V  | L=L_P*L_V | H=G*L | Exp.Success');
    fprintf('------------------------------------------------------------------------------------------------------------------------');

    for iD = 1:nD

        if isfinite(summary.ExperimentalSuccessRate_pct(iD))
            expTxt = sprintf('%5.1f%%',summary.ExperimentalSuccessRate_pct(iD));
        else
            expTxt = '  n/a ';
        end

        fprintf('%2.0f | %4d | %3d | %.3f | %.3f | %9.2f | %.3f |    %.3f   | %.3f | %s', ...
            summary.Diameter_mm(iD), ...
            summary.ForceClosureStateCount(iD), ...
            summary.TransferableStateCount(iD), ...
            summary.G_ForceClosureRedundancy(iD), ...
            summary.LP_SpatialCompatibility(iD), ...
            summary.LittleFingerUnionVolume_cm3(iD), ...
            summary.LV_ResidualTransferMobility(iD), ...
            summary.L_CombinedTransferFactor(iD), ...
            summary.H_CombinedCapability(iD), ...
            expTxt);
    end

    fprintf('========================================================================================================================');

    trendStats = struct( ...
        'Pearson_H_vs_success',NaN, ...
        'Spearman_H_vs_success',NaN, ...
        'N',0);

    validExp = isfinite(summary.ExperimentalSuccessRate_pct);

    if sum(validExp) >= 3

        x = summary.H_CombinedCapability(validExp);
        y = summary.ExperimentalSuccessRate_pct(validExp)/100;

        trendStats.N = numel(x);

        C = corrcoef(x,y);

        if numel(C) >= 4
            trendStats.Pearson_H_vs_success = C(1,2);
        end

        trendStats.Spearman_H_vs_success = ...
            spearmanSimple(x,y);

        fprintf('\nDescriptive trend comparison without probability fitting\n');
        fprintf('  Pearson r(H, success)  = %.3f\n', ...
            trendStats.Pearson_H_vs_success);
        fprintf('  Spearman rho(H, success)= %.3f\n', ...
            trendStats.Spearman_H_vs_success);
    end

    f = figure( ...
        'Color','w', ...
        'Name','Handoff capability', ...
        'Units','pixels', ...
        'Position',cfg.figurePosition);

    ax = axes(f);
    hold(ax,'on');

    ax.FontName = cfg.fontName;
    ax.FontSize = cfg.fontSizeTick;
    ax.LineWidth = cfg.axisLineWidth;
    ax.XColor = cfg.axisColor;
    ax.YColor = cfg.axisColor;
    ax.TickDir = 'in';
    ax.TickLength = [0.015 0.015];
    ax.Box = 'off';
    ax.Layer = 'top';
    ax.XGrid = 'off';
    ax.YGrid = 'off';

    yyaxis(ax,'left');
    ax.YColor = cfg.axisColor;

    pG = plot(ax,Dtargets,G,'-o', ...
        'Color',cfg.colorG, ...
        'LineWidth',cfg.lineWidthMain, ...
        'MarkerSize',cfg.markerSize, ...
        'MarkerFaceColor',cfg.colorG, ...
        'MarkerEdgeColor',cfg.colorG, ...
        'DisplayName','G');

    pL = plot(ax,Dtargets,L,'--o', ...
        'Color',cfg.colorL, ...
        'LineWidth',cfg.lineWidthAux, ...
        'MarkerSize',cfg.markerSize, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',cfg.colorL, ...
        'DisplayName','L');

    pH = plot(ax,Dtargets,H,'-^', ...
        'Color',cfg.colorH, ...
        'LineWidth',cfg.lineWidthH, ...
        'MarkerSize',cfg.markerSize+0.5, ...
        'MarkerFaceColor',cfg.colorH, ...
        'MarkerEdgeColor',cfg.colorH, ...
        'DisplayName','H');

    ylim(ax,[0,1.05]);
    yticks(ax,0:0.2:1);
    ylabel(ax,'Handoff index', ...
        'FontName',cfg.fontName, ...
        'FontSize',cfg.fontSizeLabel);

    yyaxis(ax,'right');
    ax.YColor = cfg.axisColor;

    validExp = isfinite(expRate);
    barY = expRate;

    b = bar(ax,Dtargets,barY,cfg.barWidth, ...
        'FaceColor',cfg.fillPurple, ...
        'EdgeColor',cfg.colorRing, ...
        'LineWidth',0.8, ...
        'FaceAlpha',cfg.barFaceAlpha, ...
        'DisplayName','Experimental success rate');

    ylim(ax,[0,105]);
    yticks(ax,0:20:100);
    ylabel(ax,'Experimental success rate (%)', ...
        'FontName',cfg.fontName, ...
        'FontSize',cfg.fontSizeLabel);

    for iD = 1:nD
        if validExp(iD)
            text(ax,Dtargets(iD),min(expRate(iD)+2.3,102), ...
                sprintf('%.0f%%',expRate(iD)), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom', ...
                'FontName',cfg.fontName, ...
                'FontSize',cfg.fontSizeLegend, ...
                'Color',cfg.axisColor);
        end
    end

    xlim(ax,[min(Dtargets)-4,max(Dtargets)+4]);
    xticks(ax,Dtargets);
    xlabel(ax,'Object diameter, D (mm)', ...
        'FontName',cfg.fontName, ...
        'FontSize',cfg.fontSizeLabel);

    lgd = legend(ax,[pG,pL,pH,b], ...
        {'G','L','H','Experimental success rate'}, ...
        'Location','eastoutside', ...
        'Box','off', ...
        'FontName',cfg.fontName, ...
        'FontSize',cfg.fontSizeLegend);
    lgd.ItemTokenSize = [18 10];
    ax.Units = 'normalized';
    ax.Position = [0.10 0.13 0.62 0.80];

    csvFile = fullfile(outputFolder, ...
        'thumb_index_FINAL_summary.csv');

    writetable(summary,csvFile);

    pngFile = fullfile(outputFolder, ...
        'thumb_index_FINAL.png');

    pdfFile = fullfile(outputFolder, ...
        'thumb_index_FINAL.pdf');

    set(f,'PaperUnits','centimeters');
    set(f,'PaperPosition',[0 0 18.0 10.7]);
    set(f,'PaperSize',[18.0 10.7]);
    set(f,'PaperPositionMode','manual');

    try
        print(f,pngFile,'-dpng','-r600');
    catch ME
        warning('PNG export failed: %s',ME.message);
    end

    try
        print(f,pdfFile,'-dpdf','-painters','-bestfit');
    catch ME
        warning('PDF export failed: %s',ME.message);
    end

    result = struct();

    result.config = cfg;
    result.summary = summary;
    result.trendStats = trendStats;

    result.forceClosureDiameters_mm = all_L;

    result.results = results;

    result.integrationGrid.R_mm = gridR;
    result.integrationGrid.Z_mm = gridZ;

    fprintf('\nOutput files\n');
    fprintf('  %s\n',csvFile);
    fprintf('  %s\n',pngFile);
    fprintf('  %s\n',pdfFile);
    fprintf('============================================================\n');
end

function [rCenters,zCenters,RR,ZZ] = ...
    buildCommonRZGrid(results,dr,dz)

    allRmax = [];
    allZmin = [];
    allZmax = [];

    for i = 1:numel(results)

        profile = double(results(i).RZ_profile_mm);

        if isempty(profile) || size(profile,1)<2
            continue;
        end

        R = profile(1,:);
        Z = profile(2,:);

        good = isfinite(R) & isfinite(Z);

        if ~any(good)
            continue;
        end

        R = R(good);
        Z = Z(good);

        allRmax(end+1,1) = max(abs(R)); %#ok<AGROW>
        allZmin(end+1,1) = min(Z); %#ok<AGROW>
        allZmax(end+1,1) = max(Z); %#ok<AGROW>
    end

    if isempty(allRmax)
        error('Cannot integrate empty R-Z profiles.');
    end

    rMax = max(allRmax);
    zMin = min(allZmin);
    zMax = max(allZmax);

    rEdges = 0:dr:(ceil(rMax/dr)*dr);

    if numel(rEdges)<2
        rEdges = [0 dr];
    end

    zStart = floor(zMin/dz)*dz;
    zEnd   = ceil(zMax/dz)*dz;

    zEdges = zStart:dz:zEnd;

    if numel(zEdges)<2
        zEdges = [zStart zStart+dz];
    end

    rCenters = rEdges(1:end-1) + dr/2;
    zCenters = zEdges(1:end-1) + dz/2;

    [RR,ZZ] = meshgrid(rCenters,zCenters);
end

function mask = profileMaskOnGrid(profile,RR,ZZ)

    profile = double(profile);

    mask = false(size(RR));

    if isempty(profile) || size(profile,1)<2
        return;
    end

    R = profile(1,:);
    Z = profile(2,:);

    good = isfinite(R) & isfinite(Z);

    R = abs(R(good));
    Z = Z(good);

    if numel(R)<3
        return;
    end

    P = [R(:),Z(:)];

    keep = [true; vecnorm(diff(P,1,1),2,2)>1e-9];
    P = P(keep,:);

    if size(P,1)<3
        return;
    end

    if norm(P(1,:)-P(end,:))>1e-9
        P(end+1,:) = P(1,:);
    end

    mask = inpolygon(RR,ZZ,P(:,1),P(:,2));
end

function y = normalizeByMaximum(x)

    x = double(x(:));

    m = max(x(isfinite(x)));

    if isempty(m) || ~isfinite(m) || m<=0
        y = zeros(size(x));
    else
        y = x/m;
    end
end

function rho = spearmanSimple(x,y)

    x = double(x(:));
    y = double(y(:));

    good = isfinite(x) & isfinite(y);
    x = x(good);
    y = y(good);

    if numel(x)<2
        rho = NaN;
        return;
    end

    rx = tiedRankSimple(x);
    ry = tiedRankSimple(y);

    C = corrcoef(rx,ry);

    if numel(C)>=4
        rho = C(1,2);
    else
        rho = NaN;
    end
end

function r = tiedRankSimple(x)

    x = x(:);

    [xs,ord] = sort(x);

    rs = zeros(size(xs));

    i = 1;

    while i<=numel(xs)

        j = i;

        while j<numel(xs) && abs(xs(j+1)-xs(i))<1e-12
            j = j+1;
        end

        rs(i:j) = mean(i:j);

        i = j+1;
    end

    r = zeros(size(x));
    r(ord) = rs;
end

function results = precomputeAllWorkspaces_local(config)

    if isfield(config,'numConfigs') && ~isempty(config.numConfigs)
        nConfig = config.numConfigs;
    else
        nConfig = numel(config.graspJointNums);
    end

    results = repmat( ...
        struct( ...
            'n',0, ...
            'd_max_mm',0, ...
            'RZ_profile_mm',[], ...
            'centers_max_mm',[]), ...
        1,nConfig);

    for idx = 1:nConfig

        nG = config.graspJointNums(idx);
        theta_n = nG*config.jointLim;

        L_inner = ...
            config.a*sqrt(config.b^2+1)/config.b * ...
            (exp(config.b*theta_n)-1);

        d_max = 2*L_inner/pi;

        [R,Z] = OctopusVisualizer.generateRZProfile( ...
            nG, ...
            config.njoints-nG, ...
            config, ...
            d_max);

        if isempty(R) && nG==config.njoints
            R = 0;
            Z = d_max/2;
        end

        R = double(R(:)');
        Z = double(Z(:)');

        valid = isfinite(R) & isfinite(Z);
        R = R(valid);
        Z = Z(valid);

        if isempty(R)
            error('generateRZProfile returned an empty workspace for n=%d.',nG);
        end

        Rmax = max(abs(R));
        Zmin = min(Z);
        Zmax = max(Z);

        if numel(R)<=1
            Rmax = Rmax+2;
            Zmin = Zmin-2;
            Zmax = Zmax+2;
        end

        results(idx).n = nG;
        results(idx).d_max_mm = d_max;
        results(idx).RZ_profile_mm = [R;Z];

        results(idx).centers_max_mm = ...
            [Rmax,-Rmax,Rmax,-Rmax; ...
             Zmin,Zmin,Zmax,Zmax];
    end
end

function [combined_M,combined_thumb,combined_index] = ...
    readAndCombineData_local( ...
        filename_pulp,filename_side, ...
        m_cols,thumb_cols,index_cols)

    [pulp_M,pulp_thumb,pulp_index] = ...
        readForceClosurePoints_local( ...
            filename_pulp,m_cols,thumb_cols,index_cols);

    [side_M,side_thumb,side_index] = ...
        readForceClosurePoints_local( ...
            filename_side,m_cols,thumb_cols,index_cols);

    combined_M = [pulp_M;side_M];
    combined_thumb = [pulp_thumb;side_thumb];
    combined_index = [pulp_index;side_index];
end

function [mid,thumb,index] = ...
    readForceClosurePoints_local( ...
        filename,col_m,col_t,col_i)

    mid = [];
    thumb = [];
    index = [];

    if ~exist(filename,'file')
        warning('File not found: %s',filename);
        return;
    end

    try

        opts = detectImportOptions(filename);
        opts.VariableNamingRule = 'preserve';

        data = readtable(filename,opts);

        mid = double(table2array(data(:,col_m)));
        thumb = double(table2array(data(:,col_t)));
        index = double(table2array(data(:,col_i)));

    catch ME

        warning('Error reading %s: %s',filename,ME.message);
    end
end
