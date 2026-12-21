function results = compare_little_finger_workspace_theory_experiment_FINAL(sampleInterval_s)
% Extended Data Fig. 3b. Compare measured and theoretical signed R-Z profiles.
% Use sampleInterval_s = 0 for all valid frames. Synchronize each marker pair by timestamp.
% Runs 1 and 2 use the horizontal projection of o1-o2 and the vertical world axis.
% Rotate run 3 by 180 degrees about local X. For run 4 use the o1/o2/o3 plane.
% Mirror across Y-Z to compensate for occlusion. Signed error is measured minus predicted radius.
    if nargin < 1 || isempty(sampleInterval_s)
        sampleInterval_s = 0;
    end

    if ~isscalar(sampleInterval_s) || ~isfinite(sampleInterval_s) ...
            || sampleInterval_s < 0
        error('sampleInterval_s must be a nonnegative scalar. Zero retains all valid frames.');
    end

    octopusFiles = { ...
        hbmData('mocap','little_octompus_grid1-octopus.trc'), ...
        hbmData('mocap','octompus_hand2-octopus.trc'), ...
        hbmData('mocap','octompus_reverse1-octopus.trc'), ...
        hbmData('mocap','octompus_cemian1-octopus2.trc')
        };

    unnamedFiles = { ...
        hbmData('mocap','little_octompus_grid1-Unnamed.trc'), ...
        hbmData('mocap','octompus_hand2-Unnamed.trc'), ...
        hbmData('mocap','octompus_reverse1-Unnamed.trc'), ...
        hbmData('mocap','octompus_cemian1-Unnamed.trc')
        };

    cfg = struct();

    cfg.trcUnit = 'mm';
    cfg.outputUnit = 'mm';
    cfg.sampleInterval_s = sampleInterval_s;

    cfg.normalRun1ID = 1;
    cfg.normalRun2ID = 2;
    cfg.reverseRunID = 3;
    cfg.sidePlaneRunID = 4;

    cfg.frameMode = { ...
        'global-z', ...
        'global-z', ...
        'global-z-reverse', ...
        'o1o2o3-normal-z'
        };

    cfg.smoothWindow_s = 0.10;
    cfg.maxInterpolationGap_s = 0.12;

    cfg.removeJumpOutliers = true;
    cfg.maxTipSpeed_mm_s = 1000;

    cfg.removeRun4MarkerOutliers = true;
    cfg.run4MaxRootTipDistance_mm = 200;
    cfg.run4WorldZDiagnosticThreshold_mm = 50;

    cfg.enableMirrorSymmetry = true;

    cfg.experimentalAlphaScale = 1.20;
    cfg.theoryAlphaScale = 1.20;
    cfg.experimentalHoleThreshold_mm3 = NaN;
    cfg.theoryHoleThreshold_mm3 = NaN;

    cfg.experimentalAlphaVoxel_mm = 1.5;
    cfg.theoryAlphaVoxel_mm = 1.5;
    cfg.maxAlphaShapePoints = 60000;

    cfg.a = 3.45;
    cfg.b = 0.147;
    cfg.nJoints = 22;
    cfg.nGeometrySegments = 23;
    cfg.jointLimit = pi/6;
    cfg.stepsPerJoint = 10;
    cfg.scaleSamples = 7;
    cfg.radialBinSize_mm = 1.5;
    cfg.axialBinSize_mm = 1.5;
    cfg.azimuthSamples = 96;
    cfg.minTheoryAxial_mm = -Inf;
    cfg.fabricatedStraightLength_mm = NaN;

    cfg.profileSamples = 1500;

    cfg.voxelComparisonResolution_mm = 4.0;
    cfg.maxVoxelComparisonPoints = 1.8e6;

    cfg.paperFontName = 'Arial';
    cfg.paperTickFontSize = 8.5;
    cfg.paperLabelFontSize = 9.5;
    cfg.paperLegendFontSize = 8.5;
    cfg.paperAxisLineWidth = 0.8;
    cfg.paperLineWidth = 1.8;
    cfg.paperFigureSize_cm = [8.6,7.0];

    cfg.colorTheory = [0.20,0.45,0.85];      % Blue
    cfg.colorExperiment = [0.85,0.33,0.10];  % Reddish Orange
    cfg.colorError = [0.20,0.65,0.45];       % Teal Green
    cfg.colorAxis = [0.15,0.15,0.15];

    cfg.figure4OutputDir = '.';
    cfg.figure4SavePNG = true;
    cfg.figure4SavePDF = true;

    cfg.pointDisplayDownsample = 1;

    fprintf('============================================================\n');
    fprintf('Little-finger workspace comparison across four complementary runs\n');
    fprintf('TRC units: %s (no conversion)\n',cfg.trcUnit);
    fprintf('Run 1: normal orientation, all valid points\n');
    fprintf('Run 2: second normal view, all valid points\n');
    fprintf('Run 3: inverted view after [X,Y,Z] -> [X,-Y,-Z]\n');
    fprintf('Run 4: side view transformed using o1/o2/o3\n');
    fprintf('------------------------------------------------------------\n');
    fprintf('Run 4 files: octompus_cemian1-octopus2.trc and octompus_cemian1-Unnamed.trc\n');
    fprintf('Run 4 uses o1, o2 and o3 only, excluding w1, w2 and w3.\n');
    fprintf('Run 4: lateral palm orientation in the original NOKOV world frame\n');
    fprintf('Run 4 origin O=(o1+o2)/2\n');
    fprintf('Run 4 +X: normalize(o1-o2)\n');
    fprintf('Run 4 +Z = normalize(cross(o3-o1,o2-o1)), normal to the marker plane\n');
    fprintf('Run 4 +Z follows the right-hand rule from o1o3 to o1o2.\n');
    fprintf('Run 4 +Y = Z cross X completes the local right-handed frame.\n');
    if cfg.removeRun4MarkerOutliers
        fprintf('Run 4 rejection threshold for distance from the finger base: %.1f mm\n', ...
            cfg.run4MaxRootTipDistance_mm);
        fprintf('Run 4 world Z below %.1f mm is flagged for inspection only.\n', ...
            cfg.run4WorldZDiagnosticThreshold_mm);
    end
    fprintf('------------------------------------------------------------\n');

    if cfg.sampleInterval_s == 0
        fprintf('Keeping all valid frames in each run.\n');
    else
        fprintf('Sampling every %.3f s within each run.\n',cfg.sampleInterval_s);
    end

    if cfg.enableMirrorSymmetry
        fprintf('Occlusion compensation by reflection across the Y-Z plane\n');
    end

    fprintf('============================================================\n');

    frame = [];
    time_s = [];
    timestamp = int64.empty(0,1);
    runID = [];

    w1 = zeros(0,3);
    w2 = zeros(0,3);
    w3 = zeros(0,3);
    o1 = zeros(0,3);
    o2 = zeros(0,3);
    o3 = zeros(0,3);
    tipData = zeros(0,12);

    previousEndTime_s = 0;

    for runIndex = 1:numel(octopusFiles)
        if ~isfile(octopusFiles{runIndex})
            error('Missing reference-marker TRC file: %s',octopusFiles{runIndex});
        end

        if ~isfile(unnamedFiles{runIndex})
            error('Missing unnamed-marker TRC file: %s',unnamedFiles{runIndex});
        end

        octoRun = readVariableTRC(octopusFiles{runIndex},18);
        tipRun = readVariableTRC(unnamedFiles{runIndex},12);

        [timestampRun,idxOcto,idxTip] = intersect( ...
            int64(octoRun(:,3)),int64(tipRun(:,3)),'stable');

        if isempty(timestampRun)
            error('Run %d has no shared TRC timestamps.',runIndex);
        end

        octoRun = octoRun(idxOcto,:);
        tipRun = tipRun(idxTip,:);

        timeRun_s = octoRun(:,2);
        dtRun_s = median(diff(timeRun_s),'omitnan');

        if ~isfinite(dtRun_s) || dtRun_s <= 0
            error('Invalid time column in run %d.',runIndex);
        end

        if runIndex == 1
            timeRunContinuous_s = timeRun_s-timeRun_s(1);
        else
            timeRunContinuous_s = timeRun_s-timeRun_s(1) ...
                +previousEndTime_s+dtRun_s;
        end

        previousEndTime_s = timeRunContinuous_s(end);
        nRun = size(octoRun,1);

        w1Run = nan(nRun,3);
        w2Run = nan(nRun,3);
        w3Run = nan(nRun,3);
        o1Run = nan(nRun,3);
        o2Run = nan(nRun,3);
        o3Run = nan(nRun,3);

        if runIndex <= 3
            w1Run = octoRun(:,4:6);
            w2Run = octoRun(:,7:9);
            w3Run = octoRun(:,10:12);
            o1Run = octoRun(:,13:15);
            o2Run = octoRun(:,16:18);
        else
            o1Run = octoRun(:,4:6);
            o2Run = octoRun(:,7:9);
            o3Run = octoRun(:,10:12);
        end

        frame = [frame;(numel(frame)+(1:nRun)).']; %#ok<AGROW>
        time_s = [time_s;timeRunContinuous_s]; %#ok<AGROW>
        timestamp = [timestamp;timestampRun]; %#ok<AGROW>
        runID = [runID;runIndex*ones(nRun,1)]; %#ok<AGROW>

        w1 = [w1;w1Run]; %#ok<AGROW>
        w2 = [w2;w2Run]; %#ok<AGROW>
        w3 = [w3;w3Run]; %#ok<AGROW>
        o1 = [o1;o1Run]; %#ok<AGROW>
        o2 = [o2;o2Run]; %#ok<AGROW>
        o3 = [o3;o3Run]; %#ok<AGROW>
        tipData = [tipData;tipRun]; %#ok<AGROW>

        fprintf('Run %d synchronized frames: %d\n',runIndex,nRun);
    end

    nFrame = numel(frame);

    dtCandidates = nan(4,1);
    for currentRun = 1:4
        runTime = time_s(runID == currentRun);
        dtCandidates(currentRun) = median(diff(runTime),'omitnan');
    end
    dt = median(dtCandidates,'omitnan');

    if ~isfinite(dt) || dt <= 0
        error('Invalid TRC time column. Cannot determine sample rate.');
    end

    samplingRate_Hz = 1/dt;

    rootExact = 0.5*(o1+o2);
    rootExactValid = all(isfinite(rootExact),2);

    basisX = nan(nFrame,3);
    basisY = nan(nFrame,3);
    basisZ = nan(nFrame,3);
    coordinateFrameValid = false(nFrame,1);

    sidePlaneNormal = nan(nFrame,3);
    sidePlaneNormalRuleScore = nan(nFrame,1);

    for currentRun = [cfg.normalRun1ID,cfg.normalRun2ID,cfg.reverseRunID]
        currentMask = runID == currentRun;
        d12 = o1-o2;
        d12XY = [d12(:,1),d12(:,2),zeros(nFrame,1)];

        valid = currentMask ...
            & rootExactValid ...
            & all(isfinite(d12XY),2) ...
            & vecnorm(d12XY,2,2) > eps;

        basisX(valid,:) = normalizeRows(d12XY(valid,:));
        basisZ(valid,:) = repmat([0,0,1],sum(valid),1);
        basisY(valid,:) = normalizeRows( ...
            cross(basisZ(valid,:),basisX(valid,:),2));

        if currentRun == cfg.reverseRunID
            basisY(valid,:) = -basisY(valid,:);
            basisZ(valid,:) = -basisZ(valid,:);
        end

        coordinateFrameValid(valid) = true;
    end

    sideMask = runID == cfg.sidePlaneRunID;
    sideGeometryValid = sideMask ...
        & rootExactValid ...
        & all(isfinite(o1),2) ...
        & all(isfinite(o2),2) ...
        & all(isfinite(o3),2);

    v13All = o3-o1;  % o1 -> o3
    v12All = o2-o1;  % o1 -> o2
    xDirectionAll = o1-o2;

    desiredNormalAll = cross(v13All,v12All,2);

    sideGeometryValid = sideGeometryValid ...
        & vecnorm(xDirectionAll,2,2) > eps ...
        & vecnorm(desiredNormalAll,2,2) > eps;

    sideIndex = find(sideGeometryValid);

    if ~isempty(sideIndex)
        xSide = normalizeRows(xDirectionAll(sideIndex,:));

        % cross(o3-o1, o2-o1).
        zReference = normalizeRows(desiredNormalAll(sideIndex,:));
        zSide = zReference;

        ySide = normalizeRows(cross(zSide,xSide,2));
        xSide = normalizeRows(cross(ySide,zSide,2));

        basisX(sideIndex,:) = xSide;
        basisY(sideIndex,:) = ySide;
        basisZ(sideIndex,:) = zSide;
        sidePlaneNormal(sideIndex,:) = zReference;

        sidePlaneNormalRuleScore(sideIndex) = sum(zSide.*zReference,2);
        coordinateFrameValid(sideIndex) = true;
    end

    if ~any(coordinateFrameValid & runID == cfg.normalRun1ID)
        error('Invalid reference frame for run 1.');
    end
    if ~any(coordinateFrameValid & runID == cfg.normalRun2ID)
        error('Invalid reference frame for run 2.');
    end
    if ~any(coordinateFrameValid & runID == cfg.reverseRunID)
        error('Invalid reference frame for run 3.');
    end
    if ~any(coordinateFrameValid & runID == cfg.sidePlaneRunID)
        error('Cannot establish the o1/o2/o3 reference plane for run 4.');
    end

    frameDeterminant = nan(nFrame,1);
    frameOrthogonalityError = nan(nFrame,1);

    validFrameIndex = find(coordinateFrameValid);
    for k = 1:numel(validFrameIndex)
        i = validFrameIndex(k);
        R = [basisX(i,:).',basisY(i,:).',basisZ(i,:).'];
        frameDeterminant(i) = det(R);
        frameOrthogonalityError(i) = norm(R.'*R-eye(3),'fro');
    end

    rootUsed = rootExact;

    o1Root_mm = nan(nFrame,3);
    o2Root_mm = nan(nFrame,3);
    o3Root_mm = nan(nFrame,3);

    validIndex = find(coordinateFrameValid);

    o1Root_mm(validIndex,:) = projectRowsToBasis( ...
        o1(validIndex,:)-rootUsed(validIndex,:), ...
        basisX(validIndex,:),basisY(validIndex,:),basisZ(validIndex,:));

    o2Root_mm(validIndex,:) = projectRowsToBasis( ...
        o2(validIndex,:)-rootUsed(validIndex,:), ...
        basisX(validIndex,:),basisY(validIndex,:),basisZ(validIndex,:));

    o3ValidIndex = find(coordinateFrameValid & all(isfinite(o3),2));
    o3Root_mm(o3ValidIndex,:) = projectRowsToBasis( ...
        o3(o3ValidIndex,:)-rootUsed(o3ValidIndex,:), ...
        basisX(o3ValidIndex,:),basisY(o3ValidIndex,:),basisZ(o3ValidIndex,:));

    tipCenterWorld_mm = nan(nFrame,3);
    tipMarkerCountRaw = zeros(nFrame,1);
    tipMarkerCount = zeros(nFrame,1);
    tipMarkerSpread_mm = nan(nFrame,1);
    markerLocalPerFrame = cell(nFrame,1);

    run4RemovedMarkerFrame = zeros(0,1);
    run4RemovedMarkerTime_s = zeros(0,1);
    run4RemovedMarkerTimestamp = int64.empty(0,1);
    run4RemovedMarkerSlot = zeros(0,1);
    run4RemovedMarkerWorld_mm = zeros(0,3);
    run4RemovedMarkerLocal_mm = zeros(0,3);
    run4RemovedMarkerDistance_mm = zeros(0,1);
    run4RemovedMarkerWorldZBelowDiagnostic = false(0,1);
    run4RemovedMarkerCountPerFrame = zeros(nFrame,1);

    for i = 1:nFrame
        if ~coordinateFrameValid(i)
            continue;
        end

        candidates = reshape(tipData(i,4:12),3,3).';
        visibleMarker = all(isfinite(candidates),2);
        visibleMarkerSlot = find(visibleMarker);
        pointsWorld = candidates(visibleMarker,:);

        tipMarkerCountRaw(i) = size(pointsWorld,1);

        if isempty(pointsWorld)
            continue;
        end

        pointDelta = pointsWorld-rootUsed(i,:);
        pointsLocal = projectRowsToBasis( ...
            pointDelta, ...
            repmat(basisX(i,:),size(pointDelta,1),1), ...
            repmat(basisY(i,:),size(pointDelta,1),1), ...
            repmat(basisZ(i,:),size(pointDelta,1),1));

        %   1) tipCenterWorld_mm,
        %   2) tipLocalRaw/Smooth,
        %   3) experimentalMarkerXYZ_mm,
        if cfg.removeRun4MarkerOutliers ...
                && runID(i) == cfg.sidePlaneRunID

            markerDistance_mm = vecnorm(pointsLocal,2,2);
            run4Outlier = markerDistance_mm ...
                > cfg.run4MaxRootTipDistance_mm;

            if any(run4Outlier)
                nRemoved = sum(run4Outlier);
                run4RemovedMarkerCountPerFrame(i) = nRemoved;

                run4RemovedMarkerFrame = [ ...
                    run4RemovedMarkerFrame; ...
                    repmat(frame(i),nRemoved,1)]; %#ok<AGROW>

                run4RemovedMarkerTime_s = [ ...
                    run4RemovedMarkerTime_s; ...
                    repmat(time_s(i),nRemoved,1)]; %#ok<AGROW>

                run4RemovedMarkerTimestamp = [ ...
                    run4RemovedMarkerTimestamp; ...
                    repmat(timestamp(i),nRemoved,1)]; %#ok<AGROW>

                run4RemovedMarkerSlot = [ ...
                    run4RemovedMarkerSlot; ...
                    visibleMarkerSlot(run4Outlier)]; %#ok<AGROW>

                run4RemovedMarkerWorld_mm = [ ...
                    run4RemovedMarkerWorld_mm; ...
                    pointsWorld(run4Outlier,:)]; %#ok<AGROW>

                run4RemovedMarkerLocal_mm = [ ...
                    run4RemovedMarkerLocal_mm; ...
                    pointsLocal(run4Outlier,:)]; %#ok<AGROW>

                run4RemovedMarkerDistance_mm = [ ...
                    run4RemovedMarkerDistance_mm; ...
                    markerDistance_mm(run4Outlier)]; %#ok<AGROW>

                run4RemovedMarkerWorldZBelowDiagnostic = [ ...
                    run4RemovedMarkerWorldZBelowDiagnostic; ...
                    pointsWorld(run4Outlier,3) ...
                    < cfg.run4WorldZDiagnosticThreshold_mm]; %#ok<AGROW>

                pointsWorld = pointsWorld(~run4Outlier,:);
                pointsLocal = pointsLocal(~run4Outlier,:);
            end
        end

        tipMarkerCount(i) = size(pointsWorld,1);

        if isempty(pointsWorld)
            continue;
        end

        tipCenterWorld_mm(i,:) = mean(pointsWorld,1);

        if size(pointsWorld,1) == 1
            tipMarkerSpread_mm(i) = 0;
        else
            tipMarkerSpread_mm(i) = maximumPairwiseDistance(pointsWorld);
        end

        markerLocalPerFrame{i} = pointsLocal;
    end

    run4RemovedMarkerTable = table( ...
        run4RemovedMarkerFrame,run4RemovedMarkerTime_s, ...
        run4RemovedMarkerTimestamp,run4RemovedMarkerSlot, ...
        run4RemovedMarkerWorld_mm(:,1), ...
        run4RemovedMarkerWorld_mm(:,2), ...
        run4RemovedMarkerWorld_mm(:,3), ...
        run4RemovedMarkerLocal_mm(:,1), ...
        run4RemovedMarkerLocal_mm(:,2), ...
        run4RemovedMarkerLocal_mm(:,3), ...
        run4RemovedMarkerDistance_mm, ...
        run4RemovedMarkerWorldZBelowDiagnostic, ...
        'VariableNames',{ ...
        'Frame','Time_s','Timestamp','MarkerSlot', ...
        'WorldX_mm','WorldY_mm','WorldZ_mm', ...
        'LocalX_mm','LocalY_mm','LocalZ_mm', ...
        'RootTipDistance_mm','WorldZBelowDiagnosticThreshold'});

    tipVisible = all(isfinite(tipCenterWorld_mm),2) ...
        & coordinateFrameValid;

    tipDelta = tipCenterWorld_mm-rootUsed;
    tipLocalRaw_mm = nan(nFrame,3);

    centerValidIndex = find(tipVisible);
    tipLocalRaw_mm(centerValidIndex,:) = projectRowsToBasis( ...
        tipDelta(centerValidIndex,:), ...
        basisX(centerValidIndex,:), ...
        basisY(centerValidIndex,:), ...
        basisZ(centerValidIndex,:));

    coordinateTransformError_mm = nan(nFrame,1);
    coordinateTransformError_mm(centerValidIndex) = abs( ...
        vecnorm(tipDelta(centerValidIndex,:),2,2) ...
        -vecnorm(tipLocalRaw_mm(centerValidIndex,:),2,2));

    wristRelationAngle_deg = nan(nFrame,1);

    wristValid = runID <= 3 ...
        & all(isfinite(w1),2) ...
        & all(isfinite(w2),2) ...
        & all(isfinite(w3),2) ...
        & all(isfinite(o1),2) ...
        & all(isfinite(o2),2);

    wristIndex = find(wristValid);

    if ~isempty(wristIndex)
        w23 = w3(wristIndex,:)-w2(wristIndex,:);
        wristNormal = cross( ...
            w2(wristIndex,:)-w1(wristIndex,:), ...
            w3(wristIndex,:)-w1(wristIndex,:),2);

        perpendicularInPlane = cross(wristNormal,w23,2);
        perpendicularInPlane = normalizeRows(perpendicularInPlane);
        o12Direction = normalizeRows(o1(wristIndex,:)-o2(wristIndex,:));

        alignment = abs(sum( ...
            perpendicularInPlane.*o12Direction,2));
        alignment = min(max(alignment,-1),1);

        wristRelationAngle_deg(wristIndex) = acosd(alignment);
    end

    smoothFrames = forceOdd( ...
        max(3, round(cfg.smoothWindow_s * samplingRate_Hz)));
    maxGapFrames = max(1, ...
        round(cfg.maxInterpolationGap_s * samplingRate_Hz));

    tipLocalFilled_mm = tipLocalRaw_mm;
    tipLocalSmooth_mm = nan(size(tipLocalRaw_mm));

    for currentRun = unique(runID(:)).'
        currentMask = runID == currentRun;
        currentData = tipLocalFilled_mm(currentMask,:);

        for axisIndex = 1:3
            currentData(:,axisIndex) = fillShortNaNGaps( ...
                currentData(:,axisIndex),maxGapFrames);
        end

        tipLocalFilled_mm(currentMask,:) = currentData;
        tipLocalSmooth_mm(currentMask,:) = movmedian( ...
            currentData,smoothFrames,1,'omitnan');
    end

    tipSmoothValid = all(isfinite(tipLocalSmooth_mm),2);

    tipSpeed_mm_s = nan(nFrame,1);

    if nFrame >= 2
        displacement = vecnorm( ...
            diff(tipLocalSmooth_mm,1,1), 2, 2);

        sameRun = runID(2:end) == runID(1:end-1);
        speedValue = displacement ./ diff(time_s);
        speedValue(~sameRun) = nan;
        tipSpeed_mm_s(2:end) = speedValue;
    end

    jumpValid = true(nFrame,1);

    if cfg.removeJumpOutliers
        jumpValid = ~isfinite(tipSpeed_mm_s) ...
            | tipSpeed_mm_s <= cfg.maxTipSpeed_mm_s;

        jumpMaskRaw = ~jumpValid;
        jumpMask = false(size(jumpMaskRaw));
        for currentRun = unique(runID(:)).'
            currentMask = runID == currentRun;
            jumpMask(currentMask) = movmax( ...
                double(jumpMaskRaw(currentMask)),3) > 0;
        end
        jumpValid = ~jumpMask;
    end

    trajectoryValid = tipSmoothValid & jumpValid;

    baseValidMask = trajectoryValid & coordinateFrameValid;

    run1SelectedMask = baseValidMask & runID == cfg.normalRun1ID;
    run2SelectedMask = baseValidMask & runID == cfg.normalRun2ID;
    run3SelectedMask = baseValidMask & runID == cfg.reverseRunID;
    run4SelectedMask = baseValidMask & runID == cfg.sidePlaneRunID;

    selectedDataMask = run1SelectedMask ...
        |run2SelectedMask ...
        |run3SelectedMask ...
        |run4SelectedMask;

    if cfg.sampleInterval_s == 0
        allStateMask = selectedDataMask;
    else
        allStateMask = selectTimeSamples( ...
            time_s,selectedDataMask,runID,cfg.sampleInterval_s);
    end

    allStateFrame = frame(allStateMask);
    allStateTime_s = time_s(allStateMask);
    allStateTimestamp = timestamp(allStateMask);
    allStateRunID = runID(allStateMask);
    allStateXYZ_mm = tipLocalSmooth_mm(allStateMask,:);

    if isempty(allStateXYZ_mm)
        error('No valid experimental states remain after filtering.');
    end

    selectedFrameIndex = find(allStateMask);

    experimentalMarkerXYZ_mm = zeros(0,3);
    experimentalMarkerFrame = zeros(0,1);
    experimentalMarkerRunID = zeros(0,1);

    for k = 1:numel(selectedFrameIndex)
        i = selectedFrameIndex(k);
        markerPoints = markerLocalPerFrame{i};

        if isempty(markerPoints)
            continue;
        end

        nMarker = size(markerPoints,1);

        experimentalMarkerXYZ_mm = [ ...
            experimentalMarkerXYZ_mm;markerPoints]; %#ok<AGROW>

        experimentalMarkerFrame = [ ...
            experimentalMarkerFrame; ...
            repmat(frame(i),nMarker,1)]; %#ok<AGROW>

        experimentalMarkerRunID = [ ...
            experimentalMarkerRunID; ...
            repmat(runID(i),nMarker,1)]; %#ok<AGROW>
    end

    if isempty(experimentalMarkerXYZ_mm)
        error('No valid unnamed markers remain after sampling.');
    end

    allStateID = (1:size(allStateXYZ_mm,1)).';
    allStateRadius_mm = hypot( ...
        allStateXYZ_mm(:,1),allStateXYZ_mm(:,2));
    allStateRootTipDistance_mm = vecnorm(allStateXYZ_mm,2,2);

    allStateTable = table( ...
        allStateID,allStateFrame,allStateTime_s, ...
        allStateTimestamp,allStateRunID, ...
        allStateXYZ_mm(:,1),allStateXYZ_mm(:,2),allStateXYZ_mm(:,3), ...
        allStateRadius_mm,allStateRootTipDistance_mm, ...
        'VariableNames',{ ...
        'StateID','Frame','Time_s','Timestamp','RunID', ...
        'X_mm','Y_mm','Z_mm','Radial_XY_mm','RootTipDistance_mm'});

    selectedO1Root_mm = o1Root_mm(allStateMask,:);
    selectedO2Root_mm = o2Root_mm(allStateMask,:);
    selectedO3Root_mm = o3Root_mm(allStateMask,:);

    run4O3PlaneResidual_mm = abs( ...
        o3Root_mm(runID == cfg.sidePlaneRunID,3));
    run4O12YZResidual_mm = vecnorm( ...
        (o1Root_mm(runID == cfg.sidePlaneRunID,2:3) ...
        -o2Root_mm(runID == cfg.sidePlaneRunID,2:3)),2,2);

    fprintf('Run 1 valid centres: %d\n',sum(run1SelectedMask));
    fprintf('Run 2 valid centres: %d\n',sum(run2SelectedMask));
    fprintf('Run 3 valid centres after correction: %d\n',sum(run3SelectedMask));
    fprintf('Run 4 valid centres after transformation: %d\n',sum(run4SelectedMask));
    fprintf('Run 4 rejected markers: %d\n', ...
        height(run4RemovedMarkerTable));
    fprintf('Run 4 frames with outliers: %d\n', ...
        sum(run4RemovedMarkerCountPerFrame > 0));

    if ~isempty(run4RemovedMarkerTable)
        fprintf('Run 4 rejected marker slots: ');
        fprintf('%d ',unique(run4RemovedMarkerTable.MarkerSlot));
        fprintf('\n');
        fprintf('Run 4 outlier frame range: %d -- %d\n', ...
            min(run4RemovedMarkerTable.Frame), ...
            max(run4RemovedMarkerTable.Frame));
        fprintf('Run 4 outlier distances from base: %.3f -- %.3f mm\n', ...
            min(run4RemovedMarkerTable.RootTipDistance_mm), ...
            max(run4RemovedMarkerTable.RootTipDistance_mm));
    end

    for currentRun = 1:4
        fprintf('Run %d sampled states / markers: %d / %d\n', ...
            currentRun, ...
            sum(allStateRunID == currentRun), ...
            sum(experimentalMarkerRunID == currentRun));
    end

    fprintf('Maximum rigid distance error: %.6g mm\n', ...
        max(coordinateTransformError_mm,[],'omitnan'));
    fprintf('Maximum orthogonality error: %.6g\n', ...
        max(frameOrthogonalityError,[],'omitnan'));
    fprintf('Frame determinant range: [%.6f, %.6f]\n', ...
        min(frameDeterminant,[],'omitnan'), ...
        max(frameDeterminant,[],'omitnan'));
    fprintf('Run 4 median normal alignment with the right-hand rule: %.6f\n', ...
        median(sidePlaneNormalRuleScore(runID == cfg.sidePlaneRunID), ...
        'omitnan'));
    fprintf('Median angular error for runs 1-3: %.3f deg\n', ...
        median(wristRelationAngle_deg,'omitnan'));
    fprintf('Run 4 maximum distance from o3 to the local X-Y plane: %.6g mm\n', ...
        max(run4O3PlaneResidual_mm,[],'omitnan'));
    fprintf('Run 4 maximum non-X component of o1-o2: %.6g mm\n', ...
        max(run4O12YZResidual_mm,[],'omitnan'));

    envelopeTrajectoryXYZ_mm = experimentalMarkerXYZ_mm;

    experimentalEnvelopePoints_mm = unique( ...
        round([experimentalMarkerXYZ_mm;allStateXYZ_mm],3), ...
        'rows','stable');

    if cfg.enableMirrorSymmetry
        mirroredPoints_mm = experimentalEnvelopePoints_mm;
        mirroredPoints_mm(:,1) = -mirroredPoints_mm(:,1);

        experimentalEnvelopePointsSym_mm = unique( ...
            round([experimentalEnvelopePoints_mm;mirroredPoints_mm],3), ...
            'rows','stable');
    else
        experimentalEnvelopePointsSym_mm = ...
            experimentalEnvelopePoints_mm;
    end

    [experimentalShape,experimentalAlpha_mm, ...
        experimentalVolume_mm3,experimentalAlphaPoints_mm] = ...
        buildAlphaEnvelope( ...
            experimentalEnvelopePointsSym_mm, ...
            cfg.experimentalAlphaScale, ...
            cfg.experimentalHoleThreshold_mm3, ...
            cfg.experimentalAlphaVoxel_mm, ...
            cfg.maxAlphaShapePoints);

    experimentalConvexVolume_mm3 = NaN;
    experimentalConvexFacets = [];

    try
        [experimentalConvexFacets, experimentalConvexVolume_mm3] = ...
            convhulln(experimentalAlphaPoints_mm);
    catch ME
        warning('Experimental convex hull failed: %s', ME.message);
    end

    [theoryRZ_mm, theoryStraightLength_mm, theoryAux] = ...
        generateTheoreticalWorkspaceRZ(cfg);

    fprintf('Theoretical R range: [%.2f, %.2f] mm\n', ...
        min(theoryRZ_mm(:,1)),max(theoryRZ_mm(:,1)));
    fprintf('Theoretical Z range: [%.2f, %.2f] mm\n', ...
        min(theoryRZ_mm(:,2)),max(theoryRZ_mm(:,2)));

    theoryScale = 1.0;

    if isfinite(cfg.fabricatedStraightLength_mm) ...
            && cfg.fabricatedStraightLength_mm > 0

        theoryScale = ...
            cfg.fabricatedStraightLength_mm ...
            / theoryStraightLength_mm;

        theoryRZ_mm = theoryRZ_mm * theoryScale;
        theoryStraightLength_mm = ...
            theoryStraightLength_mm * theoryScale;
    end

    theoryXYZ_mm = revolveRZToZAxisXYZ( ...
        theoryRZ_mm,cfg.azimuthSamples);

    [theoryShape,theoryAlpha_mm,theoryVolume_mm3, ...
        theoryAlphaPoints_mm] = buildAlphaEnvelope( ...
            theoryXYZ_mm, ...
            cfg.theoryAlphaScale, ...
            cfg.theoryHoleThreshold_mm3, ...
            cfg.theoryAlphaVoxel_mm, ...
            cfg.maxAlphaShapePoints);

    trajectoryInsideTheory = false( ...
        size(envelopeTrajectoryXYZ_mm,1),1);
    allStateInsideTheory = false(size(allStateXYZ_mm,1),1);

    if ~isempty(theoryShape)
        trajectoryInsideTheory = inShape( ...
            theoryShape, ...
            envelopeTrajectoryXYZ_mm(:,1), ...
            envelopeTrajectoryXYZ_mm(:,2), ...
            envelopeTrajectoryXYZ_mm(:,3));

        if ~isempty(allStateXYZ_mm)
            allStateInsideTheory = inShape( ...
                theoryShape, ...
                allStateXYZ_mm(:,1), ...
                allStateXYZ_mm(:,2), ...
                allStateXYZ_mm(:,3));
        end
    end

    experimentalTrajectoryR_mm = hypot( ...
        envelopeTrajectoryXYZ_mm(:,1), ...
        envelopeTrajectoryXYZ_mm(:,2));

    experimentalTrajectoryA_mm = ...
        envelopeTrajectoryXYZ_mm(:,3);

    experimentalProfileRA_mm = [ ...
        experimentalTrajectoryR_mm, ...
        experimentalTrajectoryA_mm];

    [theoryProfilePoly, theoryProfileHull_mm] = ...
        makeSymmetricOuterEnvelope(theoryRZ_mm);

    [experimentProfilePoly, experimentProfileHull_mm] = ...
        makeSymmetricOuterEnvelope(experimentalProfileRA_mm);

    profileIntersection = intersect( ...
        theoryProfilePoly, experimentProfilePoly);
    profileUnion = union( ...
        theoryProfilePoly, experimentProfilePoly);

    absoluteProfileIoU = ...
        safeDivide(area(profileIntersection),area(profileUnion));

    experimentalProfileCoveredByTheory = ...
        safeDivide(area(profileIntersection),area(experimentProfilePoly));

    theoryProfileCoveredByExperiment = ...
        safeDivide(area(profileIntersection),area(theoryProfilePoly));

    absoluteProfileAreaRatio = ...
        safeDivide(area(experimentProfilePoly),area(theoryProfilePoly));

    boundaryError = compareProfileBoundaries( ...
        theoryProfilePoly,experimentProfilePoly,cfg.profileSamples);

    complementAnalysis = analyzeComplementaryRuns( ...
        experimentalMarkerXYZ_mm,experimentalMarkerRunID, ...
        theoryShape,theoryProfilePoly,cfg);

    voxelOverlap = compareShapesByVoxel( ...
        theoryShape,experimentalShape, ...
        [theoryAlphaPoints_mm;experimentalAlphaPoints_mm],cfg);

    fullTrajectoryTable = table( ...
        frame,time_s,timestamp,runID, ...
        tipMarkerCountRaw,tipMarkerCount, ...
        run4RemovedMarkerCountPerFrame,tipMarkerSpread_mm, ...
        tipCenterWorld_mm(:,1), ...
        tipCenterWorld_mm(:,2), ...
        tipCenterWorld_mm(:,3), ...
        rootUsed(:,1),rootUsed(:,2),rootUsed(:,3), ...
        tipLocalRaw_mm(:,1), ...
        tipLocalRaw_mm(:,2), ...
        tipLocalRaw_mm(:,3), ...
        tipLocalSmooth_mm(:,1), ...
        tipLocalSmooth_mm(:,2), ...
        tipLocalSmooth_mm(:,3), ...
        tipSpeed_mm_s,tipVisible,coordinateFrameValid, ...
        trajectoryValid,selectedDataMask,allStateMask, ...
        frameDeterminant,frameOrthogonalityError, ...
        coordinateTransformError_mm, ...
        sidePlaneNormalRuleScore,wristRelationAngle_deg, ...
        'VariableNames',{ ...
        'Frame','Time_s','Timestamp','RunID', ...
        'TipMarkerCountRaw','TipMarkerCountClean', ...
        'Run4RemovedMarkerCount','TipMarkerSpread_mm', ...
        'TipWorld_X_mm','TipWorld_Y_mm','TipWorld_Z_mm', ...
        'RootWorld_X_mm','RootWorld_Y_mm','RootWorld_Z_mm', ...
        'TipLocalRaw_X_mm','TipLocalRaw_Y_mm','TipLocalRaw_Z_mm', ...
        'TipLocalSmooth_X_mm','TipLocalSmooth_Y_mm','TipLocalSmooth_Z_mm', ...
        'TipSpeed_mm_s','TipVisible','CoordinateFrameValid', ...
        'TrajectoryValid','SelectedDataMask','SampledStateMask', ...
        'FrameDeterminant','FrameOrthogonalityError', ...
        'RigidTransformDistanceError_mm', ...
        'Run4NormalRuleScore','WristRelationAngle_deg'});

    metrics = {};
    values = [];
    units = {};

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Data frames',nFrame,'frames');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Sampling rate',samplingRate_Hz,'Hz');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Valid fingertip frames',sum(tipVisible),'frames');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Selected center states',height(allStateTable),'states');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Measured marker points after cleaning', ...
        size(experimentalMarkerXYZ_mm,1),'points');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Run-4 removed outlier markers', ...
        height(run4RemovedMarkerTable),'points');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Run-4 frames containing removed markers', ...
        sum(run4RemovedMarkerCountPerFrame > 0),'frames');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Envelope points before symmetry reconstruction', ...
        size(experimentalEnvelopePoints_mm,1),'points');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Envelope points after symmetry reconstruction', ...
        size(experimentalEnvelopePointsSym_mm,1),'points');

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Maximum rigid-transform error', ...
        max(coordinateTransformError_mm,[],'omitnan'),'mm');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Maximum frame orthogonality error', ...
        max(frameOrthogonalityError,[],'omitnan'),'-');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Run-4 median right-hand normal-rule score', ...
        median(sidePlaneNormalRuleScore(runID == cfg.sidePlaneRunID),'omitnan'),'-');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Median o1-o2/wrist-perpendicular angle', ...
        median(wristRelationAngle_deg,'omitnan'),'deg');

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Run-4 maximum o3 local-plane normal residual', ...
        max(run4O3PlaneResidual_mm,[],'omitnan'),'mm');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Run-4 maximum o1-o2 non-X residual', ...
        max(run4O12YZResidual_mm,[],'omitnan'),'mm');

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Experimental alpha',experimentalAlpha_mm,'mm');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Experimental alpha-shape volume', ...
        experimentalVolume_mm3/1000,'cm^3');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Experimental convex-hull volume', ...
        experimentalConvexVolume_mm3/1000,'cm^3');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Theoretical alpha',theoryAlpha_mm,'mm');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Theoretical alpha-shape volume', ...
        theoryVolume_mm3/1000,'cm^3');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Theoretical straight length', ...
        theoryStraightLength_mm,'mm');

    markerCoverage = NaN;
    centerCoverage = NaN;

    if ~isempty(theoryShape)
        markerCoverage = 100*mean(trajectoryInsideTheory);
        centerCoverage = 100*mean(allStateInsideTheory);
    end

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Measured markers inside theory', ...
        markerCoverage,'%');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Center states inside theory', ...
        centerCoverage,'%');

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Absolute R-Z profile IoU', ...
        100*absoluteProfileIoU,'%');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Experimental R-Z profile covered by theory', ...
        100*experimentalProfileCoveredByTheory,'%');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Theory R-Z profile covered by experiment', ...
        100*theoryProfileCoveredByExperiment,'%');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Experimental/theoretical R-Z area ratio', ...
        100*absoluteProfileAreaRatio,'%');

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'R-Z boundary MAE',boundaryError.MAE_mm,'mm');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'R-Z boundary RMSE',boundaryError.RMSE_mm,'mm');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'R-Z boundary maximum absolute error', ...
        boundaryError.MaxAbsError_mm,'mm');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'R-Z boundary signed bias', ...
        boundaryError.Bias_mm,'mm');

    [metrics,values,units] = addMetric( ...
        metrics,values,units,'3-D voxel IoU', ...
        100*voxelOverlap.IoU,'%');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Experimental volume covered by theory', ...
        100*voxelOverlap.experimentalCoveredByTheory,'%');
    [metrics,values,units] = addMetric( ...
        metrics,values,units,'Theory volume covered by experiment', ...
        100*voxelOverlap.theoryCoveredByExperiment,'%');

    summaryTable = table( ...
        metrics(:),values(:),units(:), ...
        'VariableNames',{'Metric','Value','Unit'});

    %   ED3b left: Theoretical / Experimental reachable workspace
    %   ED3b right: R-Z signed boundary error
    plotProfileComparison( ...
        theoryProfilePoly,experimentProfilePoly, ...
        experimentalProfileRA_mm,boundaryError,cfg);

    results = struct();

    results.config = cfg;
    results.fullTrajectoryTable = fullTrajectoryTable;
    results.allStateTable = allStateTable;
    results.summaryTable = summaryTable;

    results.handFrame.description = ...
        ['Runs 1-2: global-Z frame; run 3: 180-deg local-X correction; ' ...
         'run 4: side-view frame with Z=cross(o1o3,o1o2)'];
    results.handFrame.X_world = basisX;
    results.handFrame.Y_world = basisY;
    results.handFrame.Z_world = basisZ;
    results.handFrame.determinant = frameDeterminant;
    results.handFrame.orthogonalityError = frameOrthogonalityError;
    results.handFrame.sidePlaneNormal = sidePlaneNormal;
    results.handFrame.run4NormalRuleScore = sidePlaneNormalRuleScore;

    results.run4 = struct();
    results.run4.description = ...
        ['Complementary side-view acquisition. The NOKOV world frame is unchanged, ' ...
         'so the data are transformed using the oriented o1/o2/o3 local frame.'];
    results.run4.inputOctopusFile = octopusFiles{cfg.sidePlaneRunID};
    results.run4.inputUnnamedFile = unnamedFiles{cfg.sidePlaneRunID};
    results.run4.originRule = 'O=(o1+o2)/2';
    results.run4.xAxisRule = '+X=normalize(o1-o2)';
    results.run4.zAxisRule = ...
        '+Z=normalize(cross(o3-o1,o2-o1)); normal to plane(o1,o2,o3)';
    results.run4.yAxisRule = '+Y=Z cross X';
    results.run4.selectedStateCount = sum(run4SelectedMask);
    results.run4.sampledStateCount = sum(allStateRunID == cfg.sidePlaneRunID);
    results.run4.markerCount = ...
        sum(experimentalMarkerRunID == cfg.sidePlaneRunID);
    results.run4.normalRuleScore = ...
        sidePlaneNormalRuleScore(runID == cfg.sidePlaneRunID);
    results.run4.o3LocalPlaneNormalResidual_mm = run4O3PlaneResidual_mm;
    results.run4.o12NonXResidual_mm = run4O12YZResidual_mm;
    results.run4.outlierRemovalEnabled = cfg.removeRun4MarkerOutliers;
    results.run4.maxRootTipDistance_mm = ...
        cfg.run4MaxRootTipDistance_mm;
    results.run4.worldZDiagnosticThreshold_mm = ...
        cfg.run4WorldZDiagnosticThreshold_mm;
    results.run4.removedMarkerCount = height(run4RemovedMarkerTable);
    results.run4.removedFrameCount = ...
        sum(run4RemovedMarkerCountPerFrame > 0);
    results.run4.removedMarkerTable = run4RemovedMarkerTable;
    results.run4.removedMarkerCountPerFrame = ...
        run4RemovedMarkerCountPerFrame;

    results.coordinateTransformError_mm = coordinateTransformError_mm;
    results.wristRelationAngle_deg = wristRelationAngle_deg;
    results.run4O3PlaneResidual_mm = run4O3PlaneResidual_mm;
    results.run4O12YZResidual_mm = run4O12YZResidual_mm;

    results.experimentalMarkerXYZ_mm = experimentalMarkerXYZ_mm;
    results.experimentalMarkerFrame = experimentalMarkerFrame;
    results.experimentalMarkerRunID = experimentalMarkerRunID;
    results.run4RemovedMarkerTable = run4RemovedMarkerTable;
    results.run4RemovedMarkerCountPerFrame = ...
        run4RemovedMarkerCountPerFrame;
    results.experimentalEnvelopePointsMeasured_mm = ...
        experimentalEnvelopePoints_mm;
    results.experimentalEnvelopePointsReconstructed_mm = ...
        experimentalEnvelopePointsSym_mm;
    results.experimentalAlphaPoints_mm = experimentalAlphaPoints_mm;
    results.experimentalShape = experimentalShape;
    results.experimentalAlpha_mm = experimentalAlpha_mm;
    results.experimentalVolume_mm3 = experimentalVolume_mm3;
    results.experimentalConvexVolume_mm3 = ...
        experimentalConvexVolume_mm3;
    results.experimentalConvexFacets = experimentalConvexFacets;

    results.theoryRZ_mm = theoryRZ_mm;
    results.theoryXYZ_mm = theoryXYZ_mm;
    results.theoryAlphaPoints_mm = theoryAlphaPoints_mm;
    results.theoryShape = theoryShape;
    results.theoryAlpha_mm = theoryAlpha_mm;
    results.theoryVolume_mm3 = theoryVolume_mm3;
    results.theoryStraightLength_mm = theoryStraightLength_mm;
    results.theoryScale = theoryScale;
    results.theoryAux = theoryAux;

    results.profile.theoryPoly = theoryProfilePoly;
    results.profile.experimentPoly = experimentProfilePoly;
    results.profile.IoU = absoluteProfileIoU;
    results.profile.experimentalCoveredByTheory = ...
        experimentalProfileCoveredByTheory;
    results.profile.theoryCoveredByExperiment = ...
        theoryProfileCoveredByExperiment;
    results.profile.areaRatio = absoluteProfileAreaRatio;
    results.profile.boundaryError = boundaryError;

    results.voxelOverlap = voxelOverlap;
    results.complementAnalysis = complementAnalysis;
    results.runSummaryTable = complementAnalysis.summaryTable;
    results.complementarityTable = complementAnalysis.complementarityTable;
    results.cumulativeContributionTable = complementAnalysis.cumulativeContributionTable;

    results.runSelectedMasks = { ...
        run1SelectedMask,run2SelectedMask, ...
        run3SelectedMask,run4SelectedMask};

    fprintf('\n============================================================\n');
    fprintf('Processing complete\n');
    fprintf('Combined centre states: %d\n',height(allStateTable));
    fprintf('Experimental markers after filtering: %d\n',size(experimentalMarkerXYZ_mm,1));
    fprintf('Run 4 rejected %d markers across %d frames\n', ...
        height(run4RemovedMarkerTable), ...
        sum(run4RemovedMarkerCountPerFrame > 0));
    fprintf('Envelope points before / after reflection: %d / %d\n', ...
        size(experimentalEnvelopePoints_mm,1), ...
        size(experimentalEnvelopePointsSym_mm,1));

    fprintf('Experimental alpha shape volume: %.3f cm^3\n', ...
        experimentalVolume_mm3/1000);
    fprintf('Theoretical alpha shape volume: %.3f cm^3\n', ...
        theoryVolume_mm3/1000);

    fprintf('Experimental markers within the theoretical envelope: %.2f %%\n',markerCoverage);
    fprintf('Centre states within the theoretical envelope: %.2f %%\n',centerCoverage);

    fprintf('R-Z IoU: %.2f %%\n',100*absoluteProfileIoU);
    fprintf('Experimental R-Z area covered by theory: %.2f %%\n', ...
        100*experimentalProfileCoveredByTheory);
    fprintf('Theoretical R-Z area covered by experiment: %.2f %%\n', ...
        100*theoryProfileCoveredByExperiment);

    fprintf('R-Z boundary MAE / RMSE / maximum: %.3f / %.3f / %.3f mm\n', ...
        boundaryError.MAE_mm,boundaryError.RMSE_mm, ...
        boundaryError.MaxAbsError_mm);

    fprintf('3-D voxel IoU: %.2f %%\n',100*voxelOverlap.IoU);
    fprintf('Experimental volume covered by theory: %.2f %%\n', ...
        100*voxelOverlap.experimentalCoveredByTheory);
    fprintf('Theoretical volume covered by experiment: %.2f %%\n', ...
        100*voxelOverlap.theoryCoveredByExperiment);

    fprintf('\nResults by run\n');
    disp(complementAnalysis.summaryTable);

    fprintf('Complementarity across runs\n');
    disp(complementAnalysis.complementarityTable);

    fprintf('Cumulative workspace contributions\n');
    disp(complementAnalysis.cumulativeContributionTable);

    fprintf('============================================================\n');
    fprintf('Saved Extended Data Fig. 3b as PDF and PNG.\n');
end

function plotRun4RemovedOutliers( ...
        removedTable,cleanMarkerXYZ_mm,cleanMarkerRunID)

    figure( ...
        'Color','w', ...
        'Name','Run 4 removed marker outliers', ...
        'Position',[140,120,920,720]);

    hold on;

    run4Clean = cleanMarkerXYZ_mm(cleanMarkerRunID == 4,:);

    if ~isempty(run4Clean)
        scatter3( ...
            run4Clean(:,1),run4Clean(:,2),run4Clean(:,3), ...
            6,[0.18,0.45,0.82],'.', ...
            'DisplayName','Run 4 retained markers');
    end

    scatter3( ...
        removedTable.LocalX_mm, ...
        removedTable.LocalY_mm, ...
        removedTable.LocalZ_mm, ...
        110,[0.90,0.15,0.12],'filled', ...
        'MarkerEdgeColor','k','LineWidth',0.8, ...
        'DisplayName','Rejected markers');

    for i = 1:height(removedTable)
        text( ...
            removedTable.LocalX_mm(i), ...
            removedTable.LocalY_mm(i), ...
            removedTable.LocalZ_mm(i), ...
            sprintf(' F%d',removedTable.Frame(i)), ...
            'FontSize',8);
    end

    scatter3(0,0,0,70,'k','filled', ...
        'DisplayName','Finger base O');

    xlabel('Local X / mm');
    ylabel('Local Y / mm');
    zlabel('Local Z / mm');
    title('Run 4 side view with retained and rejected markers');
    axis equal;
    grid on;
    box on;
    view(3);
    legend('Location','best');
    rotate3d on;
end

function data = readVariableTRC(filename,maxColumns)

    fid = fopen(filename,'r');

    if fid < 0
        error('Cannot open file: %s',filename);
    end

    cleaner = onCleanup(@() fclose(fid));

    for i = 1:6
        headerLine = fgetl(fid);

        if ~ischar(headerLine)
            error('TRC header has fewer than six lines: %s',filename);
        end
    end

    rows = {};
    count = 0;

    while ~feof(fid)
        line = fgetl(fid);

        if ~ischar(line) || isempty(strtrim(line))
            continue;
        end

        parts = strsplit( ...
            line,sprintf('\t'), ...
            'CollapseDelimiters',false);

        values = nan(1,maxColumns);
        nUse = min(numel(parts),maxColumns);

        for j = 1:nUse
            values(j) = str2double(parts{j});
        end

        count = count + 1;
        rows{count,1} = values; %#ok<AGROW>
    end

    if isempty(rows)
        error('No valid TRC data in %s',filename);
    end

    data = vertcat(rows{:});
end

function sampleMask = selectTimeSamples(time_s,validMask,runID,interval_s)

    sampleMask = false(size(validMask));
    runList = unique(runID(:)).';

    for currentRun = runList
        runMask = runID == currentRun;
        firstValid = find(runMask & validMask,1,'first');

        if isempty(firstValid)
            continue;
        end

        nextTime_s = time_s(firstValid);
        runIndex = find(runMask);

        for k = 1:numel(runIndex)
            i = runIndex(k);
            if validMask(i) && time_s(i) >= nextTime_s
                sampleMask(i) = true;
                nextTime_s = nextTime_s + interval_s;
            end
        end
    end
end

function Pout = rotateRowsAboutZ(P,c,s)

    c = c(:);
    s = s(:);

    if numel(c) == 1
        c = repmat(c,size(P,1),1);
        s = repmat(s,size(P,1),1);
    end

    Pout = [ ...
        c.*P(:,1)+s.*P(:,2), ...
       -s.*P(:,1)+c.*P(:,2), ...
        P(:,3)];
end

function Pout = projectRowsToBasis(P,X,Y,Z)

    Pout = [ ...
        sum(P.*X,2), ...
        sum(P.*Y,2), ...
        sum(P.*Z,2)];
end

function V = normalizeRows(V)
    rowNorm = vecnorm(V,2,2);
    rowNorm(rowNorm < eps) = nan;
    V = V ./ rowNorm;
end

function value = maximumPairwiseDistance(points)
    value = 0;

    for i = 1:size(points,1)
        for j = i+1:size(points,1)
            value = max(value,norm(points(i,:)-points(j,:)));
        end
    end
end

function n = forceOdd(n)
    if mod(n,2) == 0
        n = n + 1;
    end
end

function y = fillShortNaNGaps(x,maxGap)

    y = x;
    nanSegments = logicalSegments(isnan(x));

    for i = 1:size(nanSegments,1)
        first = nanSegments(i,1);
        last = nanSegments(i,2);
        gapLength = last-first+1;

        if gapLength <= maxGap ...
                && first > 1 ...
                && last < numel(x) ...
                && isfinite(x(first-1)) ...
                && isfinite(x(last+1))

            y(first:last) = interp1( ...
                [first-1,last+1], ...
                [x(first-1),x(last+1)], ...
                first:last);
        end
    end
end

function mask = closeShortFalseGaps(mask,maxGap)

    falseSegments = logicalSegments(~mask);

    for i = 1:size(falseSegments,1)
        first = falseSegments(i,1);
        last = falseSegments(i,2);

        if last-first+1 <= maxGap ...
                && first > 1 ...
                && last < numel(mask) ...
                && mask(first-1) ...
                && mask(last+1)

            mask(first:last) = true;
        end
    end
end

function segments = logicalSegments(mask)
    mask = mask(:);
    edge = diff([false;mask;false]);
    starts = find(edge == 1);
    ends = find(edge == -1)-1;
    segments = [starts,ends];
end

function [shape,alphaUsed,shapeVolume,reducedPoints] = ...
        buildAlphaEnvelope( ...
        points,alphaScale,holeThreshold,voxelSize_mm,maxPointCount)

    shape = [];
    alphaUsed = NaN;
    shapeVolume = NaN;

    points = points(all(isfinite(points),2),:);
    points = unique(round(points,4),'rows');

    reducedPoints = voxelReducePoints(points,voxelSize_mm);

    adaptiveVoxel_mm = voxelSize_mm;
    while size(reducedPoints,1) > maxPointCount
        adaptiveVoxel_mm = adaptiveVoxel_mm*1.25;
        reducedPoints = voxelReducePoints(points,adaptiveVoxel_mm);

        if adaptiveVoxel_mm > 10*voxelSize_mm
            break;
        end
    end

    if adaptiveVoxel_mm > voxelSize_mm
        fprintf(['For alpha shape construction the voxel size increased from %.2f mm ', ...
            'to %.2f mm, retaining %d points.\n'], ...
            voxelSize_mm,adaptiveVoxel_mm,size(reducedPoints,1));
    end

    if size(reducedPoints,1) < 4
        warning('Insufficient valid points for a 3-D alpha shape.');
        return;
    end

    if exist('alphaShape','file') ~= 2
        warning('alphaShape is unavailable in this MATLAB installation.');
        return;
    end

    try
        shape = alphaShape( ...
            reducedPoints(:,1), ...
            reducedPoints(:,2), ...
            reducedPoints(:,3));

        critical = criticalAlpha(shape,'one-region');

        if isnumeric(critical) && isscalar(critical) ...
                && isreal(critical) && isfinite(critical) ...
                && critical > 0

            desiredAlpha = double(alphaScale)*double(critical);

            if isfinite(desiredAlpha) && desiredAlpha > 0
                shape.Alpha = desiredAlpha;
            end
        end

        if isprop(shape,'HoleThreshold') ...
                && isnumeric(holeThreshold) ...
                && isscalar(holeThreshold) ...
                && isreal(holeThreshold) ...
                && isfinite(holeThreshold) ...
                && holeThreshold >= 0

            shape.HoleThreshold = double(holeThreshold);
        end

        alphaUsed = double(shape.Alpha);
        shapeVolume = double(volume(shape));

    catch ME
        warning('Alpha shape construction failed: %s',ME.message);
        shape = [];
        alphaUsed = NaN;
        shapeVolume = NaN;
    end
end

function reduced = voxelReducePoints(points,voxelSize_mm)

    if isempty(points)
        reduced = points;
        return;
    end

    if ~isscalar(voxelSize_mm) || ~isfinite(voxelSize_mm) ...
            || voxelSize_mm <= 0
        reduced = points;
        return;
    end

    voxelIndex = floor(points/voxelSize_mm);
    [~,~,group] = unique(voxelIndex,'rows','stable');

    reduced = zeros(max(group),3);

    for axisIndex = 1:3
        reduced(:,axisIndex) = accumarray( ...
            group,points(:,axisIndex),[],@mean);
    end

    reduced = unique(round(reduced,5),'rows','stable');
end

function [theoryRZ,straightLength,aux] = ...
        generateTheoreticalWorkspaceRZ(cfg)

    rCenter = @(theta) 0.5 * cfg.a * ...
        (exp(cfg.b*(theta+2*pi)) ...
        + exp(cfg.b*theta));

    unitLength = zeros(cfg.nGeometrySegments,1);

    for i = 1:cfg.nGeometrySegments
        theta0 = (i-1)*pi/6;
        theta1 = i*pi/6;

        r0 = rCenter(theta0);
        r1 = rCenter(theta1);

        unitLength(i) = sqrt( ...
            r0^2+r1^2 ...
            -2*r0*r1*cos(pi/6));
    end

    straightLength = sum( ...
        unitLength(end-cfg.nJoints+1:end));

    Qboundary = generateBoundaryConfigurations(cfg);
    Qall = addScaledConfigurations( ...
        Qboundary,cfg.scaleSamples);

    linkLength = flip( ...
        unitLength(end-cfg.nJoints+1:end)).';

    cumulativeAngle = cumsum(Qall,2);

    planarRadial = sum( ...
        -sin(cumulativeAngle) ...
        .* linkLength,2);

    planarAxial = sum( ...
        cos(cumulativeAngle) ...
        .* linkLength,2);

    planarPoints = [ ...
        planarRadial,planarAxial; ...
        0,straightLength];

    valid = all(isfinite(planarPoints),2) ...
        & planarPoints(:,2) >= cfg.minTheoryAxial_mm;

    planarPoints = planarPoints(valid,:);

    rawRZ = [ ...
        abs(planarPoints(:,1)), ...
        planarPoints(:,2)];

    radialIndex = round( ...
        rawRZ(:,1)/cfg.radialBinSize_mm);
    axialIndex = round( ...
        rawRZ(:,2)/cfg.axialBinSize_mm);

    [~,~,group] = unique( ...
        [radialIndex,axialIndex], ...
        'rows','stable');

    nGroup = max(group);
    theoryRZ = zeros(nGroup,2);

    for i = 1:nGroup
        inGroup = group == i;
        theoryRZ(i,1) = mean(rawRZ(inGroup,1));
        theoryRZ(i,2) = mean(rawRZ(inGroup,2));
    end

    theoryRZ = unique( ...
        round(theoryRZ,3), ...
        'rows','stable');

    aux = struct();
    aux.unitLength_mm = unitLength;
    aux.planarPoints_mm = planarPoints;
    aux.Qboundary = Qboundary;
    aux.Qall = Qall;
end

function Q = generateBoundaryConfigurations(cfg)
    N = cfg.nJoints;
    S = cfg.stepsPerJoint;
    limit = cfg.jointLimit;

    Q = zeros(1,N);
    q = zeros(N,1);

    % 0 -> +limit
    for i = 1:N
        for j = 1:S
            q(i) = j*limit/S;
            Q(end+1,:) = q.'; %#ok<AGROW>
        end
    end

    % +limit -> -limit
    for i = 1:N
        for j = 1:(2*S)
            q(i) = limit-j*limit/S;
            Q(end+1,:) = q.'; %#ok<AGROW>
        end
    end

    % -limit -> +limit
    for i = 1:N
        for j = 1:(2*S)
            q(i) = -limit+j*limit/S;
            Q(end+1,:) = q.'; %#ok<AGROW>
        end
    end

    q = zeros(N,1);
    Q(end+1,:) = q.'; %#ok<AGROW>

    % 0 -> -limit
    for i = 1:N
        for j = 1:S
            q(i) = -j*limit/S;
            Q(end+1,:) = q.'; %#ok<AGROW>
        end
    end

    % -limit -> +limit
    for i = 1:N
        for j = 1:(2*S)
            q(i) = -limit+j*limit/S;
            Q(end+1,:) = q.'; %#ok<AGROW>
        end
    end

    % +limit -> -limit
    for i = 1:N
        for j = 1:(2*S)
            q(i) = limit-j*limit/S;
            Q(end+1,:) = q.'; %#ok<AGROW>
        end
    end

    Q = unique(round(Q,8),'rows','stable');
end

function Qall = addScaledConfigurations(Qboundary,scaleSamples)
    scales = linspace(0,1,scaleSamples);

    Qall = zeros( ...
        size(Qboundary,1)*numel(scales), ...
        size(Qboundary,2));

    counter = 1;

    for i = 1:size(Qboundary,1)
        for j = 1:numel(scales)
            Qall(counter,:) = ...
                scales(j)*Qboundary(i,:);
            counter = counter+1;
        end
    end

    Qall = unique(round(Qall,8),'rows','stable');
end

function xyz = revolveRZToZAxisXYZ(RZ,azimuthSamples)
%   X=R cos(phi), Y=R sin(phi), Z=Z.

    phi = linspace(0,2*pi,azimuthSamples+1);
    phi(end) = [];

    xyz = zeros(size(RZ,1)*numel(phi),3);
    counter = 1;

    for i = 1:size(RZ,1)
        radius = RZ(i,1);
        axialZ = RZ(i,2);
        rows = counter:counter+numel(phi)-1;

        xyz(rows,1) = radius*cos(phi);
        xyz(rows,2) = radius*sin(phi);
        xyz(rows,3) = axialZ;

        counter = counter+numel(phi);
    end

    xyz = unique(round(xyz,3),'rows','stable');
end

function [pgon,hullPoints] = makeSymmetricOuterEnvelope(RA)

    points = [ ...
        RA(:,1),RA(:,2); ...
        -RA(:,1),RA(:,2)];

    points = points(all(isfinite(points),2),:);
    points = unique(round(points,6),'rows');

    if size(points,1) < 3
        error('Insufficient valid 2-D points for an envelope.');
    end

    hullIndex = convhull(points(:,1),points(:,2));
    hullPoints = points(hullIndex,:);

    pgon = polyshape( ...
        hullPoints(:,1),hullPoints(:,2), ...
        'Simplify',true);
end

function radius = radiusAtAxial(pgon,axialValues)

    [boundaryR,boundaryA] = boundary(pgon);

    valid = isfinite(boundaryR) ...
        & isfinite(boundaryA);

    boundaryR = boundaryR(valid);
    boundaryA = boundaryA(valid);

    if boundaryR(1) ~= boundaryR(end) ...
            || boundaryA(1) ~= boundaryA(end)

        boundaryR(end+1) = boundaryR(1);
        boundaryA(end+1) = boundaryA(1);
    end

    radius = nan(size(axialValues));

    for k = 1:numel(axialValues)
        axial = axialValues(k);
        intersections = [];

        for i = 1:numel(boundaryR)-1
            r1 = boundaryR(i);
            r2 = boundaryR(i+1);
            a1 = boundaryA(i);
            a2 = boundaryA(i+1);

            if axial >= min(a1,a2)-1e-10 ...
                    && axial <= max(a1,a2)+1e-10

                if abs(a2-a1) < 1e-12
                    intersections = [ ...
                        intersections;r1;r2]; %#ok<AGROW>
                else
                    t = (axial-a1)/(a2-a1);

                    if t >= -1e-10 && t <= 1+1e-10
                        intersections(end+1,1) = ...
                            r1+t*(r2-r1); %#ok<AGROW>
                    end
                end
            end
        end

        if ~isempty(intersections)
            radius(k) = max(abs(intersections));
        end
    end
end

function value = safeDivide(numerator,denominator)
    if isfinite(denominator) && abs(denominator) > eps
        value = numerator/denominator;
    else
        value = NaN;
    end
end

function [metrics,values,units] = addMetric( ...
        metrics,values,units,name,value,unit)

    metrics{end+1,1} = name;
    values(end+1,1) = value;
    units{end+1,1} = unit;
end

function value = percentileValue(data,percent)

    data = sort(data(isfinite(data)));

    if isempty(data)
        value = NaN;
        return;
    end

    if numel(data) == 1
        value = data(1);
        return;
    end

    percent = min(max(percent,0),100);
    position = 1+(numel(data)-1)*percent/100;
    lowerIndex = floor(position);
    upperIndex = ceil(position);

    if lowerIndex == upperIndex
        value = data(lowerIndex);
    else
        weight = position-lowerIndex;
        value = (1-weight)*data(lowerIndex) ...
            + weight*data(upperIndex);
    end
end

function result = compareProfileBoundaries(theoryPoly,experimentPoly,nSamples)

    result = struct( ...
        'Z_mm',[], ...
        'theoryRadius_mm',[], ...
        'experimentRadius_mm',[], ...
        'signedError_mm',[], ...
        'MAE_mm',NaN, ...
        'RMSE_mm',NaN, ...
        'MaxAbsError_mm',NaN, ...
        'Bias_mm',NaN, ...
        'P95AbsError_mm',NaN);

    if isempty(theoryPoly.Vertices) || isempty(experimentPoly.Vertices)
        return;
    end

    zMin = max( ...
        min(theoryPoly.Vertices(:,2)), ...
        min(experimentPoly.Vertices(:,2)));

    zMax = min( ...
        max(theoryPoly.Vertices(:,2)), ...
        max(experimentPoly.Vertices(:,2)));

    if ~isfinite(zMin) || ~isfinite(zMax) || zMax <= zMin
        return;
    end

    z = linspace(zMin,zMax,max(100,round(nSamples))).';
    rTheory = radiusAtAxial(theoryPoly,z);
    rExperiment = radiusAtAxial(experimentPoly,z);

    valid = isfinite(rTheory) & isfinite(rExperiment);
    z = z(valid);
    rTheory = rTheory(valid);
    rExperiment = rExperiment(valid);

    if isempty(z)
        return;
    end

    signedError = rExperiment-rTheory;
    absError = abs(signedError);

    result.Z_mm = z;
    result.theoryRadius_mm = rTheory;
    result.experimentRadius_mm = rExperiment;
    result.signedError_mm = signedError;
    result.MAE_mm = mean(absError);
    result.RMSE_mm = sqrt(mean(signedError.^2));
    result.MaxAbsError_mm = max(absError);
    result.Bias_mm = mean(signedError);
    result.P95AbsError_mm = percentileValue(absError,95);
end

function analysis = analyzeComplementaryRuns( ...
        markerXYZ,markerRunID,theoryShape,theoryProfilePoly,cfg)

    nRuns = 4;
    labels = { ...
        'Normal-view complementary set A', ...
        'Normal-view complementary set B', ...
        'Inverted-view complementary set', ...
        'Side-view transformed set'};

    runPolys = cell(nRuns,1);
    runProfiles = cell(nRuns,1);
    runBoundaryErrors = cell(nRuns,1);

    RunID = (1:nRuns).';
    Label = labels(:);
    MarkerCount = zeros(nRuns,1);
    XMin_mm = nan(nRuns,1);
    XMax_mm = nan(nRuns,1);
    YMin_mm = nan(nRuns,1);
    YMax_mm = nan(nRuns,1);
    ZMin_mm = nan(nRuns,1);
    ZMax_mm = nan(nRuns,1);
    MarkerInsideTheory_pct = nan(nRuns,1);
    ProfileIoU_pct = nan(nRuns,1);
    RunProfileCoveredByTheory_pct = nan(nRuns,1);
    TheoryProfileCoveredByRun_pct = nan(nRuns,1);
    BoundaryMAE_mm = nan(nRuns,1);
    BoundaryRMSE_mm = nan(nRuns,1);
    ProfileArea_mm2 = nan(nRuns,1);

    for currentRun = 1:nRuns
        points = markerXYZ(markerRunID == currentRun,:);
        MarkerCount(currentRun) = size(points,1);

        if isempty(points)
            continue;
        end

        XMin_mm(currentRun) = min(points(:,1));
        XMax_mm(currentRun) = max(points(:,1));
        YMin_mm(currentRun) = min(points(:,2));
        YMax_mm(currentRun) = max(points(:,2));
        ZMin_mm(currentRun) = min(points(:,3));
        ZMax_mm(currentRun) = max(points(:,3));

        if ~isempty(theoryShape)
            inside = inShape( ...
                theoryShape,points(:,1),points(:,2),points(:,3));
            MarkerInsideTheory_pct(currentRun) = 100*mean(inside);
        end

        profile = [hypot(points(:,1),points(:,2)),points(:,3)];
        runProfiles{currentRun} = profile;

        try
            [runPoly,~] = makeSymmetricOuterEnvelope(profile);
            runPolys{currentRun} = runPoly;
            ProfileArea_mm2(currentRun) = area(runPoly);

            intersectionPoly = intersect(runPoly,theoryProfilePoly);
            unionPoly = union(runPoly,theoryProfilePoly);

            ProfileIoU_pct(currentRun) = 100*safeDivide( ...
                area(intersectionPoly),area(unionPoly));

            RunProfileCoveredByTheory_pct(currentRun) = 100*safeDivide( ...
                area(intersectionPoly),area(runPoly));

            TheoryProfileCoveredByRun_pct(currentRun) = 100*safeDivide( ...
                area(intersectionPoly),area(theoryProfilePoly));

            boundary = compareProfileBoundaries( ...
                theoryProfilePoly,runPoly,cfg.profileSamples);

            runBoundaryErrors{currentRun} = boundary;
            BoundaryMAE_mm(currentRun) = boundary.MAE_mm;
            BoundaryRMSE_mm(currentRun) = boundary.RMSE_mm;

        catch ME
            warning('R-Z analysis failed for run %d: %s',currentRun,ME.message);
        end
    end

    mergedPoly = polyshape();
    for currentRun = 1:nRuns
        if isempty(runPolys{currentRun})
            continue;
        end
        if isempty(mergedPoly.Vertices)
            mergedPoly = runPolys{currentRun};
        else
            mergedPoly = union(mergedPoly,runPolys{currentRun});
        end
    end

    mergedArea_mm2 = area(mergedPoly);
    ExclusiveArea_mm2 = nan(nRuns,1);
    ExclusiveContributionToMerged_pct = nan(nRuns,1);
    OverlapWithOtherRuns_pct = nan(nRuns,1);

    for currentRun = 1:nRuns
        if isempty(runPolys{currentRun})
            continue;
        end

        otherUnion = polyshape();
        for otherRun = 1:nRuns
            if otherRun == currentRun || isempty(runPolys{otherRun})
                continue;
            end
            if isempty(otherUnion.Vertices)
                otherUnion = runPolys{otherRun};
            else
                otherUnion = union(otherUnion,runPolys{otherRun});
            end
        end

        if isempty(otherUnion.Vertices)
            uniquePoly = runPolys{currentRun};
            overlapArea = 0;
        else
            uniquePoly = subtract(runPolys{currentRun},otherUnion);
            overlapArea = area(intersect(runPolys{currentRun},otherUnion));
        end

        ExclusiveArea_mm2(currentRun) = area(uniquePoly);
        ExclusiveContributionToMerged_pct(currentRun) = 100*safeDivide( ...
            ExclusiveArea_mm2(currentRun),mergedArea_mm2);
        OverlapWithOtherRuns_pct(currentRun) = 100*safeDivide( ...
            overlapArea,area(runPolys{currentRun}));
    end

    summaryTable = table( ...
        RunID,Label,MarkerCount, ...
        XMin_mm,XMax_mm,YMin_mm,YMax_mm,ZMin_mm,ZMax_mm, ...
        ProfileArea_mm2,ExclusiveArea_mm2, ...
        ExclusiveContributionToMerged_pct,OverlapWithOtherRuns_pct, ...
        MarkerInsideTheory_pct,ProfileIoU_pct, ...
        RunProfileCoveredByTheory_pct,TheoryProfileCoveredByRun_pct, ...
        BoundaryMAE_mm,BoundaryRMSE_mm);

    pairA = [];
    pairB = [];
    pairLabel = {};
    PairwiseIoU_pct = [];
    AOverlap_pct = [];
    BOverlap_pct = [];
    AUniqueOutsideB_pct = [];
    BUniqueOutsideA_pct = [];

    for i = 1:nRuns-1
        for j = i+1:nRuns
            if isempty(runPolys{i}) || isempty(runPolys{j})
                continue;
            end

            intersectionPoly = intersect(runPolys{i},runPolys{j});
            unionPoly = union(runPolys{i},runPolys{j});
            intersectionArea = area(intersectionPoly);
            areaA = area(runPolys{i});
            areaB = area(runPolys{j});

            pairA(end+1,1) = i; %#ok<AGROW>
            pairB(end+1,1) = j; %#ok<AGROW>
            pairLabel{end+1,1} = sprintf('Run %d + Run %d',i,j); %#ok<AGROW>

            PairwiseIoU_pct(end+1,1) = 100*safeDivide( ...
                intersectionArea,area(unionPoly)); %#ok<AGROW>
            AOverlap_pct(end+1,1) = 100*safeDivide( ...
                intersectionArea,areaA); %#ok<AGROW>
            BOverlap_pct(end+1,1) = 100*safeDivide( ...
                intersectionArea,areaB); %#ok<AGROW>
            AUniqueOutsideB_pct(end+1,1) = 100*safeDivide( ...
                areaA-intersectionArea,areaA); %#ok<AGROW>
            BUniqueOutsideA_pct(end+1,1) = 100*safeDivide( ...
                areaB-intersectionArea,areaB); %#ok<AGROW>
        end
    end

    complementarityTable = table( ...
        pairA,pairB,pairLabel,PairwiseIoU_pct, ...
        AOverlap_pct,BOverlap_pct, ...
        AUniqueOutsideB_pct,BUniqueOutsideA_pct, ...
        'VariableNames',{ ...
        'RunA','RunB','Combination', ...
        'RZ_IoU_pct','RunA_Overlap_pct','RunB_Overlap_pct', ...
        'RunA_UniqueOutsideRunB_pct','RunB_UniqueOutsideRunA_pct'});

    CumulativeRunID = (1:nRuns).';
    AddedArea_mm2 = nan(nRuns,1);
    CumulativeArea_mm2 = nan(nRuns,1);
    AddedFractionOfFinal_pct = nan(nRuns,1);

    cumulativePoly = polyshape();
    previousArea = 0;

    for currentRun = 1:nRuns
        if ~isempty(runPolys{currentRun})
            if isempty(cumulativePoly.Vertices)
                cumulativePoly = runPolys{currentRun};
            else
                cumulativePoly = union(cumulativePoly,runPolys{currentRun});
            end
        end

        currentArea = area(cumulativePoly);
        AddedArea_mm2(currentRun) = currentArea-previousArea;
        CumulativeArea_mm2(currentRun) = currentArea;
        AddedFractionOfFinal_pct(currentRun) = 100*safeDivide( ...
            AddedArea_mm2(currentRun),mergedArea_mm2);
        previousArea = currentArea;
    end

    cumulativeContributionTable = table( ...
        CumulativeRunID,Label,AddedArea_mm2, ...
        CumulativeArea_mm2,AddedFractionOfFinal_pct, ...
        'VariableNames',{ ...
        'RunID','Label','AddedArea_mm2', ...
        'CumulativeArea_mm2','AddedFractionOfFinal_pct'});

    analysis = struct();
    analysis.labels = labels;
    analysis.runPolys = runPolys;
    analysis.runProfiles = runProfiles;
    analysis.runBoundaryErrors = runBoundaryErrors;
    analysis.mergedPoly = mergedPoly;
    analysis.mergedArea_mm2 = mergedArea_mm2;
    analysis.summaryTable = summaryTable;
    analysis.complementarityTable = complementarityTable;
    analysis.cumulativeContributionTable = cumulativeContributionTable;
end

function result = compareShapesByVoxel( ...
        theoryShape,experimentShape,supportPoints,cfg)

    result = struct( ...
        'resolution_mm',NaN, ...
        'gridPointCount',0, ...
        'intersectionVolume_mm3',NaN, ...
        'unionVolume_mm3',NaN, ...
        'theoryVolume_mm3',NaN, ...
        'experimentalVolume_mm3',NaN, ...
        'IoU',NaN, ...
        'experimentalCoveredByTheory',NaN, ...
        'theoryCoveredByExperiment',NaN);

    if isempty(theoryShape) || isempty(experimentShape)
        return;
    end

    supportPoints = supportPoints(all(isfinite(supportPoints),2),:);

    if isempty(supportPoints)
        return;
    end

    minBound = min(supportPoints,[],1);
    maxBound = max(supportPoints,[],1);

    resolution = cfg.voxelComparisonResolution_mm;
    span = maxBound-minBound;

    nAxis = max(2,ceil(span/resolution)+1);
    estimatedCount = prod(double(nAxis));

    if estimatedCount > cfg.maxVoxelComparisonPoints
        scale = (estimatedCount/cfg.maxVoxelComparisonPoints)^(1/3);
        resolution = resolution*scale;
    end

    minGrid = floor(minBound/resolution)*resolution;
    maxGrid = ceil(maxBound/resolution)*resolution;

    x = minGrid(1):resolution:maxGrid(1);
    y = minGrid(2):resolution:maxGrid(2);
    z = minGrid(3):resolution:maxGrid(3);

    totalCount = numel(x)*numel(y)*numel(z);
    chunkSize = 150000;

    theoryCount = 0;
    experimentCount = 0;
    intersectionCount = 0;
    unionCount = 0;

    [iy,iz] = ndgrid(1:numel(y),1:numel(z));
    yColumn = y(:);
    zColumn = z(:);
    yz = [yColumn(iy(:)),zColumn(iz(:))];

    query = zeros(size(yz,1),3);

    for ix = 1:numel(x)
        query(:,1) = x(ix);
        query(:,2:3) = yz;

        nQuery = size(query,1);

        for first = 1:chunkSize:nQuery
            last = min(first+chunkSize-1,nQuery);
            q = query(first:last,:);

            inTheory = inShape( ...
                theoryShape,q(:,1),q(:,2),q(:,3));
            inExperiment = inShape( ...
                experimentShape,q(:,1),q(:,2),q(:,3));

            theoryCount = theoryCount+sum(inTheory);
            experimentCount = experimentCount+sum(inExperiment);
            intersectionCount = intersectionCount+sum(inTheory & inExperiment);
            unionCount = unionCount+sum(inTheory | inExperiment);
        end
    end

    voxelVolume = resolution^3;

    result.resolution_mm = resolution;
    result.gridPointCount = totalCount;
    result.intersectionVolume_mm3 = intersectionCount*voxelVolume;
    result.unionVolume_mm3 = unionCount*voxelVolume;
    result.theoryVolume_mm3 = theoryCount*voxelVolume;
    result.experimentalVolume_mm3 = experimentCount*voxelVolume;
    result.IoU = safeDivide(intersectionCount,unionCount);
    result.experimentalCoveredByTheory = ...
        safeDivide(intersectionCount,experimentCount);
    result.theoryCoveredByExperiment = ...
        safeDivide(intersectionCount,theoryCount);
end

function plotExperimentalEnvelope( ...
        experimentalShape,symmetricEnvelopePoints, ...
        markerXYZ,markerRunID,o1Root,o2Root,o3Root,cfg)

    figure( ...
        'Color','w', ...
        'Name','Experimental workspace reconstructed from four trials', ...
        'Position',[80,60,1150,850]);

    hold on;

    if ~isempty(experimentalShape)
        hEnvelope = plot(experimentalShape);
        hEnvelope.FaceColor = [0.95,0.60,0.30];
        hEnvelope.FaceAlpha = 0.22;
        hEnvelope.EdgeColor = [0.70,0.25,0.08];
        hEnvelope.EdgeAlpha = 0.06;
    else
        hEnvelope = scatter3( ...
            symmetricEnvelopePoints(:,1), ...
            symmetricEnvelopePoints(:,2), ...
            symmetricEnvelopePoints(:,3), ...
            3,[0.95,0.60,0.30],'filled');
    end

    runMask = cell(4,1);
    for i = 1:4
        runMask{i} = markerRunID == i;
    end

    hRun1 = scatter3(markerXYZ(runMask{1},1), ...
        markerXYZ(runMask{1},2),markerXYZ(runMask{1},3), ...
        8,[0.10,0.35,0.88],'.');

    hRun2 = scatter3(markerXYZ(runMask{2},1), ...
        markerXYZ(runMask{2},2),markerXYZ(runMask{2},3), ...
        8,[0.60,0.15,0.75],'.');

    hRun3 = scatter3(markerXYZ(runMask{3},1), ...
        markerXYZ(runMask{3},2),markerXYZ(runMask{3},3), ...
        8,[0.10,0.58,0.35],'.');

    hRun4 = scatter3(markerXYZ(runMask{4},1), ...
        markerXYZ(runMask{4},2),markerXYZ(runMask{4},3), ...
        8,[0.85,0.45,0.05],'.');

    hO1 = scatter3(o1Root(:,1),o1Root(:,2),o1Root(:,3), ...
        7,[0.80,0.12,0.12],'.');

    hO2 = scatter3(o2Root(:,1),o2Root(:,2),o2Root(:,3), ...
        7,[0.12,0.55,0.20],'.');

    validO3 = all(isfinite(o3Root),2);
    hO3 = scatter3(o3Root(validO3,1), ...
        o3Root(validO3,2),o3Root(validO3,3), ...
        7,[0.20,0.20,0.20],'.');

    hRoot = scatter3(0,0,0,120,'kp','filled');

    xlabel('X / mm');
    ylabel('Y / mm');
    zlabel('Z / mm');
    title('Experimental workspace from four complementary acquisitions');

    axis equal;
    grid on;
    box on;
    view(38,25);
    rotate3d on;
    set(gca,'FontSize',11,'LineWidth',1);

    legend( ...
        [hEnvelope,hRun1,hRun2,hRun3,hRun4,hO1,hO2,hO3,hRoot], ...
        {'Symmetry-reconstructed experimental envelope', ...
         'Run 1: normal', ...
         'Run 2: complementary normal view', ...
         'Run 3: upside-down corrected', ...
         'Run 4: side-view transformed frame', ...
         'o_1','o_2','o_3','Finger root'}, ...
        'Location','best');
end

function plot3DTheoryExperiment( ...
        theoryShape,experimentalShape, ...
        theoryXYZ,markerXYZ,markerRunID,cfg)

    figure( ...
        'Color','w', ...
        'Name','Three-dimensional theory-experiment comparison', ...
        'Position',[80,60,1150,850]);

    hold on;

    if ~isempty(theoryShape)
        hTheory = plot(theoryShape);
        hTheory.FaceColor = [0.55,0.78,0.93];
        hTheory.FaceAlpha = 0.18;
        hTheory.EdgeColor = [0.25,0.48,0.68];
        hTheory.EdgeAlpha = 0.04;
    else
        hTheory = scatter3( ...
            theoryXYZ(:,1),theoryXYZ(:,2),theoryXYZ(:,3), ...
            2,[0.55,0.78,0.93],'filled');
    end

    if ~isempty(experimentalShape)
        hExperiment = plot(experimentalShape);
        hExperiment.FaceColor = [0.95,0.55,0.25];
        hExperiment.FaceAlpha = 0.28;
        hExperiment.EdgeColor = [0.70,0.22,0.06];
        hExperiment.EdgeAlpha = 0.06;
    else
        hExperiment = scatter3( ...
            markerXYZ(:,1),markerXYZ(:,2),markerXYZ(:,3), ...
            3,[0.95,0.55,0.25],'filled');
    end

    run4Mask = markerRunID == cfg.sidePlaneRunID;
    hRun4 = scatter3( ...
        markerXYZ(run4Mask,1), ...
        markerXYZ(run4Mask,2), ...
        markerXYZ(run4Mask,3), ...
        8,[0.85,0.45,0.05],'.');

    hRoot = scatter3(0,0,0,120,'kp','filled');
    hTheoryAxis = plot3( ...
        [0,0],[0,0], ...
        [min(theoryXYZ(:,3)),max(theoryXYZ(:,3))], ...
        'k--','LineWidth',1.0);

    xlabel('X / mm');
    ylabel('Y / mm');
    zlabel('Z / mm  (theoretical axial direction)');
    title('Theoretical upper bound versus complementary experimental workspace');

    axis equal;
    grid on;
    box on;
    view(38,25);
    rotate3d on;
    set(gca,'FontSize',11,'LineWidth',1);

    legend( ...
        [hTheory,hExperiment,hRun4,hRoot,hTheoryAxis], ...
        {'Theoretical outer envelope', ...
         'Experimental outer envelope', ...
         'Run 4 side-view transformed samples', ...
         'Finger root','Theoretical axial Z'}, ...
        'Location','best');
end

function plotProfileComparison( ...
        theoryPoly,experimentPoly,experimentalRZ,boundaryError,cfg) %#ok<INUSD>
% ED3b left:
%   Theoretical reachable workspace vs. Experimental reachable workspace
%   in the signed R-Z cross-section.
% ED3b right:
%   Signed radial boundary error
%       e(Z) = r_exp(Z) - r_theory(Z)

    if ~isfolder(cfg.figure4OutputDir)
        mkdir(cfg.figure4OutputDir);
    end

    figW = cfg.paperFigureSize_cm(1);
    figH = cfg.paperFigureSize_cm(2);

    % ED3b left: R-Z reachable-workspace comparison

    fig4a = figure( ...
        'Color','w', ...
        'Units','centimeters', ...
        'Position',[2,2,figW,figH], ...
        'Name','ED3b left - Reachable workspace');

    ax1 = axes(fig4a);
    hold(ax1,'on');

    hTheory = plot(ax1,theoryPoly);
    hTheory.FaceColor = cfg.colorTheory;
    hTheory.FaceAlpha = 0.10;
    hTheory.EdgeColor = cfg.colorTheory;
    hTheory.LineWidth = cfg.paperLineWidth;

    hExperiment = plot(ax1,experimentPoly);
    hExperiment.FaceColor = cfg.colorExperiment;
    hExperiment.FaceAlpha = 0.12;
    hExperiment.EdgeColor = cfg.colorExperiment;
    hExperiment.LineWidth = cfg.paperLineWidth;

    xline(ax1,0,'-', ...
        'Color',cfg.colorAxis, ...
        'LineWidth',0.7, ...
        'HandleVisibility','off');

    xlabel(ax1,'Signed radial coordinate R (mm)', ...
        'FontName',cfg.paperFontName, ...
        'FontSize',cfg.paperLabelFontSize);
    ylabel(ax1,'Axial coordinate Z (mm)', ...
        'FontName',cfg.paperFontName, ...
        'FontSize',cfg.paperLabelFontSize);

    axis(ax1,'equal');
    grid(ax1,'off');
    box(ax1,'off');

    ax1.FontName = cfg.paperFontName;
    ax1.FontSize = cfg.paperTickFontSize;
    ax1.LineWidth = cfg.paperAxisLineWidth;
    ax1.TickDir = 'in';
    ax1.TickLength = [0.012,0.012];
    ax1.XColor = cfg.colorAxis;
    ax1.YColor = cfg.colorAxis;
    ax1.Layer = 'top';

    try
        ax1.Toolbar.Visible = 'off';
    catch
    end

    lgd1 = legend(ax1,[hTheory,hExperiment], ...
        {'Theoretical reachable workspace', ...
         'Experimental reachable workspace'}, ...
        'Location','best', ...
        'Box','off', ...
        'FontName',cfg.paperFontName, ...
        'FontSize',cfg.paperLegendFontSize);
    lgd1.ItemTokenSize = [16,8];

    drawnow;

    if cfg.figure4SavePDF
        exportgraphics(fig4a, ...
            fullfile(cfg.figure4OutputDir,'ED3b_reachable_workspace.pdf'), ...
            'ContentType','vector', ...
            'BackgroundColor','white');
    end

    if cfg.figure4SavePNG
        exportgraphics(fig4a, ...
            fullfile(cfg.figure4OutputDir,'ED3b_reachable_workspace.png'), ...
            'Resolution',600, ...
            'BackgroundColor','white');
    end

    % ED3b right: signed R-Z boundary error

    fig4b = figure( ...
        'Color','w', ...
        'Units','centimeters', ...
        'Position',[2,2,figW,figH], ...
        'Name','ED3b right - Boundary error');

    ax2 = axes(fig4b);
    hold(ax2,'on');

    if ~isempty(boundaryError.Z_mm)
        plot(ax2, ...
            boundaryError.Z_mm, ...
            boundaryError.signedError_mm, ...
            '-', ...
            'Color',cfg.colorError, ...
            'LineWidth',cfg.paperLineWidth);

        yline(ax2,0,'--', ...
            'Color',cfg.colorAxis, ...
            'LineWidth',0.8, ...
            'HandleVisibility','off');

        xlabel(ax2,'Axial coordinate Z (mm)', ...
            'FontName',cfg.paperFontName, ...
            'FontSize',cfg.paperLabelFontSize);
        ylabel(ax2,'Boundary error (mm)', ...
            'FontName',cfg.paperFontName, ...
            'FontSize',cfg.paperLabelFontSize);
    else
        text(ax2,0.5,0.5,'No common boundary interval', ...
            'Units','normalized', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'FontName',cfg.paperFontName, ...
            'FontSize',cfg.paperLabelFontSize);
    end

    grid(ax2,'off');
    box(ax2,'off');

    ax2.FontName = cfg.paperFontName;
    ax2.FontSize = cfg.paperTickFontSize;
    ax2.LineWidth = cfg.paperAxisLineWidth;
    ax2.TickDir = 'in';
    ax2.TickLength = [0.012,0.012];
    ax2.XColor = cfg.colorAxis;
    ax2.YColor = cfg.colorAxis;
    ax2.Layer = 'top';

    try
        ax2.Toolbar.Visible = 'off';
    catch
    end

    drawnow;

    if cfg.figure4SavePDF
        exportgraphics(fig4b, ...
            fullfile(cfg.figure4OutputDir,'ED3b_boundary_error.pdf'), ...
            'ContentType','vector', ...
            'BackgroundColor','white');
    end

    if cfg.figure4SavePNG
        exportgraphics(fig4b, ...
            fullfile(cfg.figure4OutputDir,'ED3b_boundary_error.png'), ...
            'Resolution',600, ...
            'BackgroundColor','white');
    end

    fprintf('Extended Data Fig. 3b files\n');
    fprintf('  %s\n',fullfile(cfg.figure4OutputDir,'ED3b_reachable_workspace.pdf'));
    fprintf('  %s\n',fullfile(cfg.figure4OutputDir,'ED3b_boundary_error.pdf'));
end

function plotComplementaryCoverage(complementAnalysis,cfg)

    figure( ...
        'Color','w', ...
        'Name','Complementary R-Z workspace coverage', ...
        'Position',[100,100,860,720]);

    hold on;

    faceColors = [ ...
        0.10,0.35,0.88; ...
        0.60,0.15,0.75; ...
        0.10,0.58,0.35; ...
        0.85,0.45,0.05];

    handles = gobjects(0);
    labels = {};

    for currentRun = 1:4
        pgon = complementAnalysis.runPolys{currentRun};

        if isempty(pgon)
            continue;
        end

        h = plot(pgon);
        h.FaceColor = faceColors(currentRun,:);
        h.FaceAlpha = 0.10;
        h.EdgeColor = faceColors(currentRun,:);
        h.LineWidth = 1.6;

        handles(end+1) = h; %#ok<AGROW>
        labels{end+1} = sprintf('Run %d',currentRun); %#ok<AGROW>
    end

    if isfield(complementAnalysis,'mergedPoly') ...
            && ~isempty(complementAnalysis.mergedPoly.Vertices)
        hMerged = plot(complementAnalysis.mergedPoly);
        hMerged.FaceColor = 'none';
        hMerged.EdgeColor = [0,0,0];
        hMerged.LineStyle = '--';
        hMerged.LineWidth = 2.2;
        handles(end+1) = hMerged; %#ok<AGROW>
        labels{end+1} = 'Merged complementary envelope'; %#ok<AGROW>
    end

    xline(0,'k-','LineWidth',0.8);
    xlabel('Signed radial coordinate R / mm');
    ylabel('Axial coordinate Z / mm');
    title('Complementary R-Z workspace coverage from four acquisition orientations');
    axis equal;
    grid on;
    box on;
    set(gca,'FontSize',11,'LineWidth',1);

    if ~isempty(handles)
        legend(handles,labels,'Location','best');
    end
end
