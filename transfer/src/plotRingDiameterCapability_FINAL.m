function result = plotRingDiameterCapability_FINAL(outputFolder)
% Fig. 4a. Evaluate the fixed-hook receiver at each target diameter.
% Combine lock availability and first-capture closure margin using their maximum.
% Compute residual mobility inside the local handoff envelope in the R-Z plane.
% plotRingDiameterCapability_FINAL
%       G_L(D) = 1, if any lock state can accommodate D
%              = 0, otherwise
%       G_B(D) = (theta_max - theta_c(D)) / (theta_max - theta_min)
%       G_R(D) = max(G_L(D), G_B(D))
%       L_P(D) = N_overlap(D) / N_receiver(D)
%       Omega_R^handoff:
%       V_V,R(D) =
%           Vol( Omega_L(D) intersect Omega_R^handoff )
%       L_V,R(D) = V_V,R(D) / max_D V_V,R(D)
%       L_R(D) = L_P(D) * L_V,R(D)
%       H_R(D) = G_R(D) * L_R(D)
%   1) computeRingGraspCentersAndDiameters_relaxed.m
%   2) computeRingBendGraspCentersAndDiameters_firstCapture.m

    if nargin < 1 || isempty(outputFolder)
        outputFolder = '.';
    end

    if ~exist(outputFolder,'dir')
        mkdir(outputFolder);
    end

    fprintf('============================================================\n');
    fprintf('Twist-to-Fixed-hook transferability by diameter\n');
    fprintf('============================================================\n');

    cfg.D_targets_mm = [10 20 30 40 50];

    [successTable,expRate] = hbmSuccess(cfg.D_targets_mm,'Hook');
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

    cfg.fixedN50 = [];

    cfg.ringBaseOffset_mm = [0,-15,0];

    cfg.octopusOrigin_mm = [0,-35.06,0];

    cfg.useResidualVolumeInFinalH = false;

    config = OctopusVisualizer.defineParameters();

    if ~isfield(config,'d_min') || isempty(config.d_min)
        config.d_min = ...
            config.a*(1+exp(config.b*pi));
    end

    results = precomputeOctopusWorkspaces_local(config);

    fprintf('Little-finger d_min = %.3f mm\n',config.d_min);
    fprintf('Little-finger d_max range = %.3f to %.3f mm\n', ...
        min([results.d_max_mm]), ...
        max([results.d_max_mm]));

    fprintf('\nGenerating ring-finger candidates...\n');

    [centers_lock,D_lock,lockMeta,lockModelName] = ...
        callRingLockModel_local();

    [centers_bend,D_bend,bendMeta,bendModelName] = ...
        callRingBendModel_local();

    fprintf('Latch model: %s\n',lockModelName);
    fprintf('Bend  model: %s\n',bendModelName);

    centers_lock = double(centers_lock);
    centers_bend = double(centers_bend);

    D_lock = double(D_lock(:));
    D_bend = double(D_bend(:));

    goodLock = ...
        all(isfinite(centers_lock),2) & ...
        isfinite(D_lock) & ...
        D_lock>0;

    goodBend = ...
        all(isfinite(centers_bend),2) & ...
        isfinite(D_bend) & ...
        D_bend>0;

    centers_lock = centers_lock(goodLock,:);
    D_lock = D_lock(goodLock);

    centers_bend = centers_bend(goodBend,:);
    D_bend = D_bend(goodBend);

    if isfield(bendMeta,'theta_per_point_deg') && ...
       numel(bendMeta.theta_per_point_deg)==numel(goodBend)

        bendThetaPerPoint_deg = ...
            double(bendMeta.theta_per_point_deg(goodBend));

        bendAbductionPerPoint_deg = ...
            double(bendMeta.abduction_per_point_deg(goodBend));
    else
        bendThetaPerPoint_deg = nan(size(D_bend));
        bendAbductionPerPoint_deg = nan(size(D_bend));
    end

    centers_all = [centers_lock;centers_bend];
    D_all = [D_lock;D_bend];

    all_M_global = centers_all + cfg.ringBaseOffset_mm;

    fprintf('Latch-only candidates: %d\n',size(centers_lock,1));
    fprintf('Bend candidates: %d\n',size(centers_bend,1));
    fprintf('Total ring-finger candidates: %d\n',size(centers_all,1));

    if isempty(D_all)
        error('No ring-finger candidates found.');
    end

    if ~isempty(D_lock)
        fprintf('Lock envelope-capacity range: %.3f ~ %.3f mm\n', ...
            min(D_lock),max(D_lock));
    end
    if ~isempty(D_bend)
        fprintf('Bend closing-gap sample range: %.3f ~ %.3f mm\n', ...
            min(D_bend),max(D_bend));
    end

    Dtargets = cfg.D_targets_mm(:);
    nD = numel(Dtargets);

    N_lock_support = zeros(nD,1);
    N_bend_support = zeros(nD,1);
    N_receiver = zeros(nD,1);

    captureTheta_deg = nan(nD,1);
    captureGap_mm = nan(nD,1);
    captureType = strings(nD,1);

    receiverCentersByD = cell(nD,1);
    receiverBranchByD = cell(nD,1);

    C_lock_global = ...
        all_M_global(1:size(centers_lock,1),:);

    C_bend_global = ...
        all_M_global(size(centers_lock,1)+1:end,:);

    if ~isfield(bendMeta,'validThetaTable') || ...
       isempty(bendMeta.validThetaTable)
        error('Missing validThetaTable in the bend first-capture model.');
    end

    Tgap = sortrows(bendMeta.validThetaTable,'Theta_deg');

    thetaMinValid = min(Tgap.Theta_deg);
    thetaMaxValid = max(Tgap.Theta_deg);
    thetaSpanValid = thetaMaxValid-thetaMinValid;

    if ~isfinite(thetaSpanValid) || thetaSpanValid<=0
        error('Invalid bend angle range for G_B.');
    end

    for iD = 1:nD

        D = Dtargets(iD);

        lockSupport = ...
            D <= (D_lock + cfg.receiverHalfWindow_mm);

        N_lock_support(iD) = sum(lockSupport);

        kCap = find( ...
            Tgap.Gap_mm <= D + cfg.receiverHalfWindow_mm, ...
            1,'first');

        if isempty(kCap)

            bendFirstMask = false(size(D_bend));
            captureType(iD) = "NoCapture";

        else

            thetaCap = Tgap.Theta_deg(kCap);
            gapCap = Tgap.Gap_mm(kCap);

            captureTheta_deg(iD) = thetaCap;
            captureGap_mm(iD) = gapCap;

            if kCap==1
                captureType(iD) = "InitialCapture";
            else
                captureType(iD) = "FirstCrossing";
            end

            bendFirstMask = ...
                abs(bendThetaPerPoint_deg-thetaCap) < 1e-9;

            if ~any(bendFirstMask)
                error('D=%g mm: no 3-D first-capture state at theta=%.3f deg.', ...
                    D,thetaCap);
            end
        end

        N_bend_support(iD) = sum(bendFirstMask);

        receiverCentersByD{iD} = [ ...
            C_lock_global(lockSupport,:); ...
            C_bend_global(bendFirstMask,:)];

        receiverBranchByD{iD} = [ ...
            repmat("LockCapacity",sum(lockSupport),1); ...
            repmat("BendFirstCapture",sum(bendFirstMask),1)];

        N_receiver(iD) = size(receiverCentersByD{iD},1);
    end

    G_L = double(N_lock_support>0);

    G_B = zeros(nD,1);

    for iD = 1:nD

        if captureType(iD)=="NoCapture" || ...
           ~isfinite(captureTheta_deg(iD))

            G_B(iD) = 0;

        else

            G_B(iD) = ...
                (thetaMaxValid-captureTheta_deg(iD)) / ...
                thetaSpanValid;

            G_B(iD) = min(max(G_B(iD),0),1);
        end
    end

    G_R = max(G_L,G_B);

    G_count = normalizeByMaximum(N_receiver);

    fprintf('\n====================================================================================================\n');
    fprintf('Ring receiver capability diagnostics\n');
    fprintf('Valid Bend theta range = [%.3f, %.3f] deg\n', ...
        thetaMinValid,thetaMaxValid);
    fprintf('----------------------------------------------------------------------------------------------------\n');
    fprintf('D | capture type    | theta_c | gap_c | G_L | G_B | G_R | N_lock | N_bend(first) | G_count(diag)\n');
    fprintf('----------------------------------------------------------------------------------------------------\n');

    for iD = 1:nD
        fprintf('%2.0f | %-15s | %7.3f | %5.2f | %.2f | %.3f | %.3f | %6d | %13d | %.3f\n', ...
            Dtargets(iD), ...
            char(captureType(iD)), ...
            captureTheta_deg(iD), ...
            captureGap_mm(iD), ...
            G_L(iD), ...
            G_B(iD), ...
            G_R(iD), ...
            N_lock_support(iD), ...
            N_bend_support(iD), ...
            G_count(iD));
    end

    fprintf('====================================================================================================\n');

    N_overlap = zeros(nD,1);
    L_P = zeros(nD,1);

    for iD = 1:nD

        D = Dtargets(iD);
        M_D = receiverCentersByD{iD};

        if isempty(M_D)

            N_overlap(iD) = 0;
            L_P(iD) = 0;
            continue;
        end

        idsN = find( ...
            (D>=config.d_min) & ...
            ([results.d_max_mm]' >= D));

        compatible = false(size(M_D,1),1);

        for jj = 1:numel(idsN)

            res = results(idsN(jj));

            idsCheck = find(~compatible);

            for kk = 1:numel(idsCheck)

                k = idsCheck(kk);

                compatible(k) = ...
                    OctopusVisualizer.checkInWorkspace( ...
                        M_D(k,:), ...
                        cfg.octopusOrigin_mm, ...
                        res.centers_max_mm, ...
                        res.RZ_profile_mm);
            end

            if all(compatible)
                break;
            end
        end

        N_overlap(iD) = sum(compatible);
        L_P(iD) = N_overlap(iD)/N_receiver(iD);
    end

    [gridR,gridZ,RR,ZZ] = ...
        buildCommonRZGrid( ...
            results,cfg.dr_mm,cfg.dz_mm);

    fprintf('R-Z integration grid: %d x %d = %d points\n', ...
        numel(gridR),numel(gridZ),numel(RR));

    V_L_mm3 = zeros(nD,1);
    admissibleNCount = zeros(nD,1);
    admissibleNList = strings(nD,1);

    unionMaskByD = cell(nD,1);

    for iD = 1:nD

        D = Dtargets(iD);

        if D==50 && ~isempty(cfg.fixedN50)

            idsN = find([results.n]==cfg.fixedN50);

            if ~isempty(idsN)

                okSize = ...
                    D>=config.d_min && ...
                    D<=results(idsN).d_max_mm;

                if ~okSize
                    idsN = [];
                end
            end

        else

            admissible = ...
                (D>=config.d_min) & ...
                ([results.d_max_mm]' >= D);

            idsN = find(admissible);
        end

        admissibleNCount(iD) = numel(idsN);

        if isempty(idsN)

            admissibleNList(iD) = "";
            V_L_mm3(iD) = 0;
            unionMaskByD{iD} = false(size(RR));

        else

            nVals = [results(idsN).n];
            admissibleNList(iD) = ...
                strjoin(string(nVals),'|');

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

            unionMaskByD{iD} = unionMask;
        end
    end

    L_V_global = normalizeByMaximum(V_L_mm3);

    %% ======================== 6. Ring-local transfer factor ==========

    %   r = sqrt((x-x0)^2 + (y-y0)^2)
    %   z = z-z0

    allHandoffCenters = zeros(0,3);

    for iD = 1:nD
        if ~isempty(receiverCentersByD{iD})
            allHandoffCenters = [ ...
                allHandoffCenters; ...
                receiverCentersByD{iD}]; %#ok<AGROW>
        end
    end

    allHandoffCenters = unique(allHandoffCenters,'rows');

    if size(allHandoffCenters,1) < 3
        error('Insufficient receiver centres for a local ring-finger handoff region.');
    end

    dxH = allHandoffCenters(:,1) - cfg.octopusOrigin_mm(1);
    dyH = allHandoffCenters(:,2) - cfg.octopusOrigin_mm(2);
    rH = sqrt(dxH.^2 + dyH.^2);
    zH = allHandoffCenters(:,3) - cfg.octopusOrigin_mm(3);

    goodH = isfinite(rH) & isfinite(zH);
    rH = rH(goodH);
    zH = zH(goodH);

    RZ_handoff = unique([rH,zH],'rows');

    if size(RZ_handoff,1) < 3 || rank(RZ_handoff-mean(RZ_handoff,1)) < 2
        error('Degenerate R-Z projection of ring-finger handoff centres.');
    end

    kH = convhull(RZ_handoff(:,1),RZ_handoff(:,2));
    handoffHullR = RZ_handoff(kH,1);
    handoffHullZ = RZ_handoff(kH,2);

    handoffRegionMask = inpolygon( ...
        RR,ZZ, ...
        handoffHullR,handoffHullZ);

    %   V_V,R(D) = Vol(Omega_L(D) intersect Omega_R^handoff)
    %   dV = 2*pi*r*dr*dz

    V_local_mm3 = zeros(nD,1);

    for iD = 1:nD

        localMask = ...
            unionMaskByD{iD} & handoffRegionMask;

        V_local_mm3(iD) = ...
            sum(2*pi*RR(localMask),'omitnan') * ...
            cfg.dr_mm * cfg.dz_mm;
    end

    L_V_local = normalizeByMaximum(V_local_mm3);

    % 3) Ring transfer factor

    L = L_P .* L_V_local;

    H = G_R .* L;

    H_globalResidual_diag = ...
        G_R .* L_P .* L_V_global;

    theoreticalFeasible = ...
        (N_receiver>0) & ...
        (N_overlap>0) & ...
        (V_local_mm3>0);

    fprintf('\n===============================================================================================================================\n');
    fprintf('Ring local-residual transferability\n');
    fprintf('-------------------------------------------------------------------------------------------------------------------------------\n');
    fprintf('D |  G_R  | N_overlap/N_R |  L_P  | V_local(cm^3) | L_V,R | L_R=L_P*L_V,R | H_R=G_R*L_R | L_V,global(diag) | Feasible\n');
    fprintf('-------------------------------------------------------------------------------------------------------------------------------\n');

    for iD = 1:nD
        fprintf('%2.0f | %.3f | %4d/%4d      | %.3f | %12.3f | %.3f |      %.3f      |     %.3f     |       %.3f        | %d\n', ...
            Dtargets(iD), ...
            G_R(iD), ...
            N_overlap(iD), ...
            N_receiver(iD), ...
            L_P(iD), ...
            V_local_mm3(iD)/1000, ...
            L_V_local(iD), ...
            L(iD), ...
            H(iD), ...
            L_V_global(iD), ...
            theoreticalFeasible(iD));
    end

    fprintf('===============================================================================================================================\n');



    summary = table( ...
        Dtargets, ...
        captureType, ...
        captureTheta_deg, ...
        captureGap_mm, ...
        G_L, ...
        G_B, ...
        G_R, ...
        N_lock_support, ...
        N_bend_support, ...
        N_receiver, ...
        G_count, ...
        N_overlap, ...
        L_P, ...
        admissibleNCount, ...
        admissibleNList, ...
        V_L_mm3, ...
        V_L_mm3/1000, ...
        L_V_global, ...
        V_local_mm3, ...
        V_local_mm3/1000, ...
        L_V_local, ...
        L, ...
        H, ...
        H_globalResidual_diag, ...
        theoreticalFeasible, ...
        successTable.SuccessCount, ...
        successTable.TotalTrials, ...
        successTable.SuccessRate_pct, ...
        'VariableNames',{ ...
        'Diameter_mm', ...
        'BendCaptureType', ...
        'BendCaptureTheta_deg', ...
        'BendCaptureGap_mm', ...
        'GL_LockAvailability', ...
        'GB_BendClosureMargin', ...
        'GR_RingReceiverCapability', ...
        'LockCapacityStateCount', ...
        'BendFirstCaptureStateCount', ...
        'ReceiverSupportedStateCount', ...
        'G_CountDiagnostic', ...
        'DirectOverlapCount', ...
        'LP_DirectSpatialCompatibility', ...
        'AdmissibleNCount', ...
        'AdmissibleNList', ...
        'LittleFingerGlobalVolume_mm3', ...
        'LittleFingerGlobalVolume_cm3', ...
        'LV_GlobalResidualMobility_Diagnostic', ...
        'RingLocalResidualVolume_mm3', ...
        'RingLocalResidualVolume_cm3', ...
        'LVR_RingLocalResidualMobility', ...
        'LR_RingTransferFactor', ...
        'HR_Final', ...
        'H_GlobalResidual_Diagnostic', ...
        'TheoreticalFeasible', ...
        'ExperimentalSuccessCount', ...
        'ExperimentalTotalTrials', ...
        'ExperimentalSuccessRate_pct'});

    trendStats = struct( ...
        'Pearson_HR_vs_success',NaN, ...
        'Spearman_HR_vs_success',NaN, ...
        'N',0, ...
        'SuccessIsConstant',false);

    validExp = ...
        isfinite(summary.ExperimentalSuccessRate_pct);

    if sum(validExp)>=3

        y = ...
            summary.ExperimentalSuccessRate_pct(validExp)/100;

        trendStats.N = numel(y);

        if max(y)-min(y) < 1e-12

            trendStats.SuccessIsConstant = true;

            fprintf('\nSuccess rate is constant across all valid diameters (e.g. 100%%).\n');
            fprintf('Skipping Pearson and Spearman correlations because the success rate has zero variance.\n');

        else

            x = summary.HR_Final(validExp);

            C = corrcoef(x,y);

            if numel(C)>=4
                trendStats.Pearson_HR_vs_success = C(1,2);
            end

            trendStats.Spearman_HR_vs_success = ...
                spearmanSimple_local(x,y);

            fprintf('\nAssociation between H_R and experimental success rate\n');
            fprintf('  Pearson r = %.3f\n', ...
                trendStats.Pearson_HR_vs_success);
            fprintf('  Spearman rho = %.3f\n', ...
                trendStats.Spearman_HR_vs_success);
        end
    end

    f = figure( ...
        'Color','w', ...
        'Name','Ring local-residual handoff capability', ...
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

    % -------- Left axis: only G / L / H --------
    yyaxis(ax,'left');
    ax.YColor = cfg.axisColor;

    pG = plot(ax,Dtargets,G_R,'-o', ...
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

    % -------- Right axis: experimental success bars --------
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
        'ring_FINAL_summary.csv');

    pngFile = fullfile(outputFolder, ...
        'ring_FINAL.png');

    pdfFile = fullfile(outputFolder, ...
        'ring_FINAL.pdf');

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

    result.ringCentersLocal_mm = centers_all;
    result.ringCentersGlobal_mm = all_M_global;
    result.ringDiameters_mm = D_all;

    result.latchCentersLocal_mm = centers_lock;
    result.latchDiameters_mm = D_lock;
    result.lockModelName = lockModelName;
    result.lockMeta = lockMeta;

    result.bendCentersLocal_mm = centers_bend;
    result.bendDiameters_mm = D_bend;
    result.bendModelName = bendModelName;
    result.bendMeta = bendMeta;

    result.GL_LockAvailability = G_L;
    result.GB_BendClosureMargin = G_B;
    result.GR_RingReceiverCapability = G_R;
    result.G_CountDiagnostic = G_count;
    result.LP_DirectSpatialCompatibility = L_P;
    result.LV_GlobalResidualMobilityDiagnostic = L_V_global;
    result.RingLocalResidualVolume_mm3 = V_local_mm3;
    result.LVR_RingLocalResidualMobility = L_V_local;
    result.LR_TransferFactor = L;
    result.HR_Final = H;
    result.H_GlobalResidualDiagnostic = H_globalResidual_diag;

    result.RingHandoffCentersGlobal_mm = allHandoffCenters;
    result.RingHandoffHullR_mm = handoffHullR;
    result.RingHandoffHullZ_mm = handoffHullZ;

    result.receiverCentersByDiameter_mm = receiverCentersByD;
    result.receiverBranchByDiameter = receiverBranchByD;
    result.N_LockCapacity = N_lock_support;
    result.N_BendDirectCapture = N_bend_support;
    result.N_ReceiverSupported = N_receiver;
    result.BendCaptureType = captureType;
    result.BendCaptureTheta_deg = captureTheta_deg;
    result.BendCaptureGap_mm = captureGap_mm;
    result.BendThetaMinValid_deg = thetaMinValid;
    result.BendThetaMaxValid_deg = thetaMaxValid;
    result.bendThetaPerPoint_deg = bendThetaPerPoint_deg;
    result.bendAbductionPerPoint_deg = bendAbductionPerPoint_deg;

    result.results = results;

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

        good = isfinite(R)&isfinite(Z);

        if ~any(good)
            continue;
        end

        R = R(good);
        Z = Z(good);

        allRmax(end+1,1) = ...
            max(abs(R)); %#ok<AGROW>

        allZmin(end+1,1) = ...
            min(Z); %#ok<AGROW>

        allZmax(end+1,1) = ...
            max(Z); %#ok<AGROW>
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

    rCenters = ...
        rEdges(1:end-1)+dr/2;

    zCenters = ...
        zEdges(1:end-1)+dz/2;

    [RR,ZZ] = ...
        meshgrid(rCenters,zCenters);
end

function mask = ...
    profileMaskOnGrid(profile,RR,ZZ)

    profile = double(profile);

    mask = false(size(RR));

    if isempty(profile) || ...
       size(profile,1)<2
        return;
    end

    R = profile(1,:);
    Z = profile(2,:);

    good = isfinite(R)&isfinite(Z);

    R = abs(R(good));
    Z = Z(good);

    if numel(R)<3
        return;
    end

    P = [R(:),Z(:)];

    keep = [ ...
        true; ...
        vecnorm(diff(P,1,1),2,2)>1e-9];

    P = P(keep,:);

    if size(P,1)<3
        return;
    end

    if norm(P(1,:)-P(end,:))>1e-9
        P(end+1,:) = P(1,:);
    end

    mask = ...
        inpolygon( ...
            RR,ZZ,P(:,1),P(:,2));
end

function [centers,D,meta,modelName] = callRingLockModel_local()

    if exist('computeRingGraspCentersAndDiameters_relaxed','file')~=2
        error([ ...
            'Required relaxed lock model: ' newline ...
            'computeRingGraspCentersAndDiameters_relaxed.m' newline ...
            'Add this file to the MATLAB path.']);
    end

    [centers,D,meta] = ...
        computeRingGraspCentersAndDiameters_relaxed();

    modelName = ...
        'computeRingGraspCentersAndDiameters_relaxed';
end

function [centers,D,meta,modelName] = callRingBendModel_local()

    if exist('computeRingBendGraspCentersAndDiameters_firstCapture','file')~=2
        error([ ...
            'Required first-capture bend model: ' newline ...
            'computeRingBendGraspCentersAndDiameters_firstCapture.m' newline ...
            'Add this file to the MATLAB path.']);
    end

    [centers,D,meta] = ...
        computeRingBendGraspCentersAndDiameters_firstCapture();

    modelName = ...
        'computeRingBendGraspCentersAndDiameters_firstCapture';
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

function results = ...
    precomputeOctopusWorkspaces_local(config)

    if isfield(config,'numConfigs') && ...
       ~isempty(config.numConfigs)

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

        [R,Z] = ...
            OctopusVisualizer.generateRZProfile( ...
                nG,nF,config,d_max);

        if isempty(R) && nG==22
            R = 0;
            Z = (d_max/20)*10;
        end

        R = double(R(:)');
        Z = double(Z(:)');

        good = isfinite(R)&isfinite(Z);

        R = R(good);
        Z = Z(good);

        results(idx).n = nG;
        results(idx).d_max_mm = d_max;
        results(idx).RZ_profile_mm = [R;Z];

        if isempty(R)
            results(idx).centers_max_mm = zeros(2,4);
            continue;
        end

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

        while j<numel(xs) && ...
              abs(xs(j+1)-xs(i))<1e-12

            j = j+1;
        end

        rs(i:j) = mean(i:j);
        i = j+1;
    end

    r = zeros(size(x));
    r(ord) = rs;
end
