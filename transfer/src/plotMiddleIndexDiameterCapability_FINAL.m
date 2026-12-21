function result = plotMiddleIndexDiameterCapability_FINAL(outputFolder)
% Fig. 4a. Compute scissor-grip capability in blocks of middle and index point pairs.
% Use pair separation as diameter and the midpoint as the candidate centre.
% Normalize receiver counts and residual volume across the five tested diameters.
% plotMiddleIndexDiameterCapability_FINAL
%   G(D) = N_MI(D) / max_D N_MI(D)
%   L_P(D) = N_T(D) / N_MI(D)
%   L_V(D) = V_L(D) / max_D V_L(D)
%   L(D) = L_P(D) * L_V(D)
%   H(D) = G(D) * L(D)
%   M = (pMiddle + pIndex)/2
%   OctopusVisualizer.m
%   data/middle_workspace_samples.csv
%   data/index_workspace_samples.csv

    if nargin < 1 || isempty(outputFolder)
        outputFolder = '.';
    end

    if ~exist(outputFolder,'dir')
        mkdir(outputFolder);
    end

    fprintf('============================================================\n');
    fprintf('Twist-to-Scissor-grip transferability by diameter\n');
    fprintf('============================================================\n');

    cfg.D_targets_mm = [10 20 30 40 50];

    [successTable,expRate] = hbmSuccess(cfg.D_targets_mm,'Scissor');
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

    cfg.receiverHalfWindow_mm = 0.5;

    cfg.dr_mm = 0.5;
    cfg.dz_mm = 0.5;

    cfg.fixedN50 = 20;

    cfg.octopus_origin_mm = [0, -35.06, 0];

    cfg.receiverCountBlockSize = 400;

    cfg.middleFile = hbmData('middle_workspace_samples.csv');

    cfg.indexFile = hbmData('index_workspace_samples.csv');

    if isempty(cfg.middleFile)
        error(['Missing middle_workspace_samples.csv.' newline ...
               'Check the data directory.']);
    end

    if isempty(cfg.indexFile)
        error(['Missing index_workspace_samples.csv.' newline ...
               'Check the data directory.']);
    end

    config = OctopusVisualizer.defineParameters();

    if ~isfield(config,'d_min') || isempty(config.d_min)
        config.d_min = config.a*(1+exp(config.b*pi));
    end

    results = precomputeAllWorkspaces_local(config);

    fprintf('Little-finger d_min = %.3f mm\n',config.d_min);
    fprintf('Little-finger d_max range = %.3f to %.3f mm\n', ...
        min([results.d_max_mm]),max([results.d_max_mm]));

    middle = readTheoryPoints_local(cfg.middleFile);
    index  = readTheoryPoints_local(cfg.indexFile);

    if isempty(middle) || isempty(index)
        error('Cannot read index or middle finger workspace samples.');
    end

    fprintf('Middle finger samples: %d\n',size(middle,1));
    fprintf('Index finger samples: %d\n',size(index,1));
    fprintf('Total candidate pairs: %.0f\n', ...
        double(size(middle,1))*double(size(index,1)));

    Dtargets = cfg.D_targets_mm(:);

    fprintf('\nCounting receiver configurations and spatially compatible states...\n');

    [N_receiver,N_transferable] = ...
        countMiddleIndexPairsAndTransferableByDiameter( ...
            middle,index,Dtargets, ...
            cfg.receiverHalfWindow_mm, ...
            cfg.receiverCountBlockSize, ...
            config,results,cfg);

    G = normalizeByMaximum(N_receiver);

    L_P = zeros(size(N_receiver));
    hasReceiver = N_receiver > 0;
    L_P(hasReceiver) = ...
        N_transferable(hasReceiver) ./ N_receiver(hasReceiver);

    [gridR,gridZ,RR,ZZ] = ...
        buildCommonRZGrid(results,cfg.dr_mm,cfg.dz_mm);

    fprintf('R-Z integration grid: %d x %d = %d points\n', ...
        numel(gridR),numel(gridZ),numel(RR));

    nD = numel(Dtargets);

    V_L_mm3 = zeros(nD,1);
    admissibleNCount = zeros(nD,1);
    admissibleNList = strings(nD,1);

    fprintf('\n============================================================================================================\n');
    fprintf('D(mm) | N_MI | N_T |    G    |   L_P   | admissible n | Little-finger volume (cm^3)\n');
    fprintf('------------------------------------------------------------------------------------------------------------\n');

    for iD = 1:nD

        D = Dtargets(iD);

        if D==50 && ~isempty(cfg.fixedN50)

            idsN = find([results.n]==cfg.fixedN50);

            if ~isempty(idsN)

                sizeOK = ...
                    D >= config.d_min && ...
                    D <= results(idsN).d_max_mm;

                if ~sizeOK
                    idsN = [];
                end
            end

        else

            admissible = ...
                (D >= config.d_min) & ...
                ([results.d_max_mm]' >= D);

            idsN = find(admissible);
        end

        admissibleNCount(iD) = numel(idsN);

        if isempty(idsN)

            admissibleNList(iD) = "";
            V_L_mm3(iD) = 0;

        else

            nVals = [results(idsN).n];
            admissibleNList(iD) = strjoin(string(nVals),'|');

            unionMask = false(size(RR));

            for jj = 1:numel(idsN)

                maskN = profileMaskOnGrid( ...
                    results(idsN(jj)).RZ_profile_mm, ...
                    RR,ZZ);

                unionMask = unionMask | maskN;
            end

            V_L_mm3(iD) = ...
                sum(2*pi*RR(unionMask),'omitnan') * ...
                cfg.dr_mm * cfg.dz_mm;
        end

        fprintf('%5.0f | %5d | %4d | %7.3f | %7.3f | %12s | %26.3f\n', ...
            D, ...
            N_receiver(iD), ...
            N_transferable(iD), ...
            G(iD), ...
            L_P(iD), ...
            char(admissibleNList(iD)), ...
            V_L_mm3(iD)/1000);
    end

    fprintf('============================================================================================================\n');

    L_V = normalizeByMaximum(V_L_mm3);

    L = L_P .* L_V;

    H = G .* L;



    summary = table( ...
        Dtargets, ...
        N_receiver, ...
        N_transferable, ...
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
        'MiddleIndexCandidateCount', ...
        'TransferableCandidateCount', ...
        'G_ReceiverConfigurationRedundancy', ...
        'LP_SpatialCompatibility', ...
        'AdmissibleNCount', ...
        'AdmissibleNList', ...
        'LittleFingerUnionVolume_mm3', ...
        'LittleFingerUnionVolume_cm3', ...
        'LV_ResidualTransferMobility', ...
        'L_TransferFactor', ...
        'H_CombinedCapability', ...
        'ExperimentalSuccessCount', ...
        'ExperimentalTotalTrials', ...
        'ExperimentalSuccessRate_pct'});

    fprintf('\n========================================================================================================================\n');
    fprintf('D | N_MI | N_T |   G   |  L_P  |  L_V  | L=L_P*L_V | H=G*L | Exp.Success\n');
    fprintf('------------------------------------------------------------------------------------------------------------------------\n');

    for iD = 1:nD

        if isfinite(summary.ExperimentalSuccessRate_pct(iD))
            expTxt = sprintf('%5.1f%%', ...
                summary.ExperimentalSuccessRate_pct(iD));
        else
            expTxt = '  n/a ';
        end

        fprintf('%2.0f | %5d | %4d | %.3f | %.3f | %.3f |    %.3f    | %.3f | %s\n', ...
            summary.Diameter_mm(iD), ...
            summary.MiddleIndexCandidateCount(iD), ...
            summary.TransferableCandidateCount(iD), ...
            summary.G_ReceiverConfigurationRedundancy(iD), ...
            summary.LP_SpatialCompatibility(iD), ...
            summary.LV_ResidualTransferMobility(iD), ...
            summary.L_TransferFactor(iD), ...
            summary.H_CombinedCapability(iD), ...
            expTxt);
    end

    fprintf('========================================================================================================================\n');

    trendStats = struct( ...
        'Pearson_H_vs_success',NaN, ...
        'Spearman_H_vs_success',NaN, ...
        'N',0);

    validExp = isfinite(summary.ExperimentalSuccessRate_pct);

    if sum(validExp)>=3

        x = summary.H_CombinedCapability(validExp);
        y = summary.ExperimentalSuccessRate_pct(validExp)/100;

        trendStats.N = numel(x);

        C = corrcoef(x,y);

        if numel(C)>=4
            trendStats.Pearson_H_vs_success = C(1,2);
        end

        trendStats.Spearman_H_vs_success = ...
            spearmanSimple_local(x,y);

        fprintf('\nAssociation between H and experimental success rate\n');
        fprintf('  Pearson r = %.3f\n', ...
            trendStats.Pearson_H_vs_success);
        fprintf('  Spearman rho = %.3f\n', ...
            trendStats.Spearman_H_vs_success);
    end

    f = figure( ...
        'Color','w', ...
        'Name','Middle-Index handoff capability', ...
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
        'middle_index_FINAL_summary.csv');

    pngFile = fullfile(outputFolder, ...
        'middle_index_FINAL.png');

    pdfFile = fullfile(outputFolder, ...
        'middle_index_FINAL.pdf');

    writetable(summary,csvFile);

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

    result.middleTheory = middle;
    result.indexTheory = index;
    result.N_Receiver = N_receiver;
    result.N_Transferable = N_transferable;
    result.G_ReceiverConfigurationRedundancy = G;
    result.LP_SpatialCompatibility = L_P;
    result.LV_ResidualTransferMobility = L_V;
    result.L_TransferFactor = L;
    result.H_CombinedCapability = H;
    result.results = results;

    fprintf('\nOutput files\n');
    fprintf('  %s\n',csvFile);
    fprintf('  %s\n',pngFile);
    fprintf('  %s\n',pdfFile);
    fprintf('============================================================\n');
end

function [counts,transferCounts] = ...
    countMiddleIndexPairsAndTransferableByDiameter( ...
        middle,index,Dtargets,tol,blockSize,config,results,cfg)

    nM = size(middle,1);
    nI = size(index,1);
    nD = numel(Dtargets);

    counts = zeros(nD,1);
    transferCounts = zeros(nD,1);

    workspaceGeom = prepareWorkspaceGeometry_local(results);

    for i0 = 1:blockSize:nM

        i1 = min(i0+blockSize-1,nM);
        P = middle(i0:i1,:);

        dx = P(:,1)-index(:,1).';
        dy = P(:,2)-index(:,2).';
        dz = P(:,3)-index(:,3).';

        dist = sqrt(dx.^2+dy.^2+dz.^2);

        for kD = 1:nD

            D = Dtargets(kD);
            candidateMask = abs(dist-D)<=tol;

            nCandidateBlock = nnz(candidateMask);
            counts(kD) = counts(kD) + nCandidateBlock;

            if nCandidateBlock==0
                continue;
            end

            [ii,jj] = find(candidateMask);

            M = [ ...
                (P(ii,1)+index(jj,1))/2, ...
                (P(ii,2)+index(jj,2))/2, ...
                (P(ii,3)+index(jj,3))/2];

            pairSize = dist(candidateMask);
            pairSize = pairSize(:);

            transferable = false(nCandidateBlock,1);

            if D==50 && ~isempty(cfg.fixedN50)
                idsResult = find([results.n]==cfg.fixedN50);
            else
                idsResult = 1:numel(results);
            end

            for jjN = 1:numel(idsResult)

                idR = idsResult(jjN);
                res = results(idR);

                sizeOK = ...
                    pairSize >= config.d_min & ...
                    pairSize <= res.d_max_mm;

                active = sizeOK & ~transferable;

                if ~any(active)
                    continue;
                end

                idsActive = find(active);

                inside = pointsInWorkspaceVectorized_local( ...
                    M(idsActive,:), ...
                    cfg.octopus_origin_mm, ...
                    res, ...
                    workspaceGeom(idR));

                transferable(idsActive(inside)) = true;

                if all(transferable)
                    break;
                end
            end

            transferCounts(kD) = ...
                transferCounts(kD) + nnz(transferable);
        end

        fprintf('  Middle %d / %d\r',i1,nM);
    end

    fprintf('\n');

    counts = double(counts);
    transferCounts = double(transferCounts);
end

function geom = prepareWorkspaceGeometry_local(results)

    geom = repmat(struct( ...
        'boundaryR',[], ...
        'boundaryZ',[], ...
        'usePolygon',false), ...
        numel(results),1);

    for i = 1:numel(results)

        profile = double(results(i).RZ_profile_mm);

        if isempty(profile) || size(profile,1)<2
            continue;
        end

        R = profile(1,:);
        Z = profile(2,:);

        good = isfinite(R) & isfinite(Z);
        R = R(good);
        Z = Z(good);

        if numel(R)<3
            continue;
        end

        try
            kk = convhull(R,Z);
            geom(i).boundaryR = R(kk);
            geom(i).boundaryZ = Z(kk);
            geom(i).usePolygon = true;
        catch
            geom(i).usePolygon = false;
        end
    end
end

function inside = pointsInWorkspaceVectorized_local( ...
    M,origin,res,geom)

    n = size(M,1);
    inside = false(n,1);

    if n==0
        return;
    end

    Z_min = min(res.centers_max_mm(2,:)) + origin(3);
    Z_max = max(res.centers_max_mm(2,:)) + origin(3);
    R_max = max(abs(res.centers_max_mm(1,:)));

    distR = sqrt( ...
        (M(:,1)-origin(1)).^2 + ...
        (M(:,2)-origin(2)).^2);

    zLocal = M(:,3)-origin(3);

    inCylinder = ...
        M(:,3)>=Z_min & ...
        M(:,3)<=Z_max & ...
        distR<=R_max;

    if ~any(inCylinder)
        return;
    end

    ids = find(inCylinder);

    if geom.usePolygon
        inside(ids) = inpolygon( ...
            distR(ids), ...
            zLocal(ids), ...
            geom.boundaryR, ...
            geom.boundaryZ);
    else
        inside(ids) = true;
    end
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
        error('All little-finger R-Z profiles are empty.');
    end

    rMax = max(allRmax);
    zMin = min(allZmin);
    zMax = max(allZmax);

    rEdges = 0:dr:(ceil(rMax/dr)*dr);

    if numel(rEdges)<2
        rEdges = [0 dr];
    end

    zStart = floor(zMin/dz)*dz;
    zEnd = ceil(zMax/dz)*dz;

    zEdges = zStart:dz:zEnd;

    if numel(zEdges)<2
        zEdges = [zStart,zStart+dz];
    end

    rCenters = rEdges(1:end-1)+dr/2;
    zCenters = zEdges(1:end-1)+dz/2;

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

    keep = [true;vecnorm(diff(P,1,1),2,2)>1e-9];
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

    finiteX = x(isfinite(x));

    if isempty(finiteX)
        y = zeros(size(x));
        return;
    end

    m = max(finiteX);

    if m<=0
        y = zeros(size(x));
    else
        y = x/m;
    end
end

function P = readTheoryPoints_local(filename)

    P = zeros(0,3);

    if isempty(filename) || exist(filename,'file')~=2
        return;
    end

    A = readmatrix(filename);

    if size(A,2)<3
        return;
    end

    P = double(A(:,1:3));

    P = P(all(isfinite(P),2),:);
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
        nF = config.njoints-nG;

        theta_n = nG*config.jointLim;

        L_inner = ...
            config.a*sqrt(config.b^2+1)/config.b * ...
            (exp(config.b*theta_n)-1);

        d_max = 2*L_inner/pi;

        [R,Z] = OctopusVisualizer.generateRZProfile( ...
            nG,nF,config,d_max);

        if isempty(R) && nG==22
            R = 0;
            Z = (d_max/20)*10;
        end

        R = double(R(:)');
        Z = double(Z(:)');

        good = isfinite(R) & isfinite(Z);

        R = R(good);
        Z = Z(good);

        if isempty(R)
            continue;
        end

        results(idx).n = nG;
        results(idx).d_max_mm = d_max;
        results(idx).RZ_profile_mm = [R;Z];

        Rmax = max(abs(R));
        Zmin = min(Z);
        Zmax = max(Z);

        if numel(R)<=1
            Rmax = Rmax+2;
            Zmin = Zmin-2;
            Zmax = Zmax+2;
        end

        results(idx).centers_max_mm = [ ...
            Rmax,-Rmax,Rmax,-Rmax; ...
            Zmin,Zmin,Zmax,Zmax];
    end
end

function rho = spearmanSimple_local(x,y)

    x = double(x(:));
    y = double(y(:));

    good = isfinite(x)&isfinite(y);

    x = x(good);
    y = y(good);

    if numel(x)<2
        rho = NaN;
        return;
    end

    rx = tiedRankSimple_local(x);
    ry = tiedRankSimple_local(y);

    C = corrcoef(rx,ry);

    if numel(C)>=4
        rho = C(1,2);
    else
        rho = NaN;
    end
end

function r = tiedRankSimple_local(x)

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
