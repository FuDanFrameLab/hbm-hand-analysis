function [centersVol, Dvol_list, meta] = ...
    computeRingGraspCentersAndDiameters_relaxed()
% Estimate lock candidates from the ring-finger envelope.
% Use the largest inscribed circle within each admissible loop. Before self-contact,
% check the opening against the inscribed diameter. Return positions and diameters in mm.
    pi_ = pi;

    a = 14.5;
    b = 9.5;
    c = 14.5;
    d = 9.5;

    l1 = 6;
    l2 = 12.8;
    l3 = 14;
    l4 = 4.8;

    rotation_coeff = ...
        [0.000003, -0.001101, 0.319578, -0.000168];

    link_coeffs = [
        -0.000133, 0.039094, -0.000419;
        -0.000471, 0.108997, -0.025009;
        -0.000387, 0.094274, -0.023346;
        -0.000334, 0.077406, -0.016683;
        -0.000272, 0.065032, -0.012332;
        -0.000239, 0.055208, -0.011899;
        -0.000201, 0.046624, -0.010049;
        -0.000170, 0.039375, -0.008486;
        -0.000144, 0.033253, -0.007167;
        -0.000121, 0.028083, -0.006053;
        -0.000102, 0.023717, -0.005112;
        -0.000087, 0.020030, -0.004317;
        -0.000073, 0.016916, -0.003646
    ];

    len = ...
        [8.06, 7.62, 7.2, 6.8, 6.43, 6.07, 5.74, ...
         5.42, 5.13, 4.84, 4.58, 4.33, 4.0];

    max_angles = ...
        [30, 80, 80, 80, 80, 80, 80, ...
         80, 80, 80, 80, 80, 75];

    friction_factors = ...
        [7, 2.8, 2.4, 2.5, 2.8, 3.5, 5, ...
         6.8, 12, 14.5, 16, 18.5, 20];

    cfg.theta_values = 0:1:60;

    cfg.abduction_angles = ...
        (0:-1:-20)*pi_/180;

    cfg.nDistalContactSegments = 3;

    cfg.selfContactTol_mm = 1.0;

    cfg.fingerContactTol_mm = 0.8;

    % mouthWidth <= mouthToDiameterRatio * D_in
    cfg.preSelfMouthToDiameterRatio = 1;

    cfg.preSelfMaxMouthWidth_mm = Inf;

    cfg.requireContactXPositive = true;

    cfg.requireCenterXPositive = true;

    %   P -> S -> B3 -> D3 -> B2 -> D2 -> B1 -> D1 -> Q
    cfg.excludeRootBodyEdge = true;

    % cfg.excludeRootBodyEdge = false;

    cfg.minLoopArea_mm2 = 5.0;

    cfg.rejectSelfIntersectingLoop = true;

    cfg.inscribedGridStep_mm = 0.50;
    cfg.inscribedRefineLevels = 3;
    cfg.inscribedRefineFactor = 4;
    cfg.inscribedRefineHalfWidthCells = 4;

    rotate_x = @(th) [ ...
        1,0,0; ...
        0,cos(th),-sin(th); ...
        0,sin(th), cos(th)];

    centersVol = zeros(0,3);
    Dvol_list = zeros(0,1);

    thetaRows = struct([]);
    candidateRows = struct([]);
    allLoopRows = struct([]);

    firstClosureTheta = NaN;
    firstClosureType = "None";

    nTentacleFinger = 0;
    nSelf = 0;

    fprintf('============================================================\n');
    fprintf('Ring-finger workspace from closed envelopes and maximum inscribed circles\n');
    fprintf('============================================================\n');
    fprintf('Pre-self: tentacle-finger open-envelope caging\n');
    fprintf('Post/self-contact: tentacle-self closed envelope\n');
    fprintf('Pre-self caging: mouth width <= %.2f * inscribed diameter\n', ...
        cfg.preSelfMouthToDiameterRatio);
    fprintf('No valid envelope -> no grasp candidate\n');
    fprintf('Self contact tolerance   = %.2f mm\n', ...
        cfg.selfContactTol_mm);
    fprintf('============================================================\n');

    for theta_deg = cfg.theta_values

        beta2 = 195-theta_deg;

        beta11_deg = ...
            -0.000001*beta2^3 + ...
             0.001923*beta2^2 - ...
             0.103298*beta2 + ...
             8.930262;

        beta11 = beta11_deg*pi_/180;

        [P2,S2,bodySegs,bodyPath,okBody] = ...
            buildRingFourbarGeometry2D_local( ...
                beta11,a,b,c,d,l1,l2,l3,l4);

        if ~okBody
            continue;
        end

        torque = ...
            rotation_coeff(1)*theta_deg^3 + ...
            rotation_coeff(2)*theta_deg^2 + ...
            rotation_coeff(3)*theta_deg + ...
            rotation_coeff(4);

        oct_angles = ...
            computeOctopusAngles_local( ...
                torque, ...
                link_coeffs, ...
                friction_factors, ...
                max_angles);

        link_points = ...
            calculateOctopusLinkPoints2D_local( ...
                P2,S2,oct_angles,len);

        tentacleSegs = ...
            polylineToSegments2D_local(link_points);

        selfCandidates = ...
            findSelfContactCandidates_local( ...
                tentacleSegs, ...
                cfg.nDistalContactSegments, ...
                cfg.selfContactTol_mm, ...
                cfg.requireContactXPositive);

        fingerCandidates = ...
            findFingerPocketCandidates_local( ...
                tentacleSegs, ...
                bodyPath, ...
                cfg.nDistalContactSegments, ...
                cfg.requireContactXPositive, ...
                cfg.excludeRootBodyEdge, ...
                cfg.preSelfMaxMouthWidth_mm);

        thetaSolutions = struct([]);

        if isempty(selfCandidates)

            for k = 1:numel(fingerCandidates)

                info = fingerCandidates(k);

                [loopPts,loopOK,loopDiag] = ...
                    buildTentacleFingerPocket_local( ...
                        link_points,bodyPath,info,cfg);

                if ~loopOK
                    continue;
                end

                [C2,Rin,okCircle,circleDiag] = ...
                    largestInscribedCirclePolygon_local( ...
                        loopPts,cfg);

                if ~okCircle
                    continue;
                end

                if cfg.requireCenterXPositive && C2(1)<=0
                    continue;
                end

                Din = 2*Rin;
                mouthWidth = info.Gap_mm;

                cageOK = ...
                    mouthWidth <= ...
                    cfg.preSelfMouthToDiameterRatio * Din + 1e-9;

                if ~cageOK
                    continue;
                end

                sol = emptyLoopSolution_local();

                sol.Theta_deg = theta_deg;
                sol.ClosureType = "TentacleFingerCaging";
                sol.CenterX_2D = C2(1);
                sol.CenterZ_2D = C2(2);
                sol.Radius_mm = Rin;
                sol.Diameter_mm = Din;
                sol.LoopArea_mm2 = loopDiag.Area_mm2;
                sol.ContactGap_mm = mouthWidth;
                sol.MouthToDiameterRatio = mouthWidth / max(Din,eps);
                sol.TentacleSegment = info.TentacleSegment;
                sol.OtherSegment = info.BodyEdge;
                sol.BodyEdge = info.BodyEdge;
                sol.SelfEarlySegment = NaN;
                sol.SelfDistalSegment = NaN;
                sol.FinalSearchStep_mm = circleDiag.FinalStep_mm;

                thetaSolutions = ...
                    appendStruct_local(thetaSolutions,sol);

                allLoopRows = ...
                    appendStruct_local(allLoopRows,sol);
            end
        end

        % B. Tentacle-Self closure

        for k = 1:numel(selfCandidates)

            info = selfCandidates(k);

            [loopPts,loopOK,loopDiag] = ...
                buildSelfContactLoop_local( ...
                    link_points,info,cfg);

            if ~loopOK
                continue;
            end

            [C2,Rin,okCircle,circleDiag] = ...
                largestInscribedCirclePolygon_local( ...
                    loopPts,cfg);

            if ~okCircle
                continue;
            end

            if cfg.requireCenterXPositive && C2(1)<=0
                continue;
            end

            sol = emptyLoopSolution_local();

            sol.Theta_deg = theta_deg;
            sol.ClosureType = "TentacleSelf";
            sol.CenterX_2D = C2(1);
            sol.CenterZ_2D = C2(2);
            sol.Radius_mm = Rin;
            sol.Diameter_mm = 2*Rin;
            sol.LoopArea_mm2 = loopDiag.Area_mm2;
            sol.ContactGap_mm = info.Gap_mm;
            sol.MouthToDiameterRatio = NaN;
            sol.TentacleSegment = info.DistalSegment;
            sol.OtherSegment = info.EarlySegment;
            sol.BodyEdge = NaN;
            sol.SelfEarlySegment = info.EarlySegment;
            sol.SelfDistalSegment = info.DistalSegment;
            sol.FinalSearchStep_mm = circleDiag.FinalStep_mm;

            thetaSolutions = ...
                appendStruct_local(thetaSolutions,sol);

            allLoopRows = ...
                appendStruct_local(allLoopRows,sol);
        end

        tr = struct();
        tr.Theta_deg = theta_deg;
        tr.NumFingerContacts = numel(fingerCandidates);
        tr.NumSelfContacts = numel(selfCandidates);
        tr.NumValidClosedLoops = numel(thetaSolutions);
        tr.HasClosedEnvelope = ~isempty(thetaSolutions);
        tr.SelectedClosureType = "None";
        tr.SelectedDiameter_mm = NaN;
        tr.SelectedCenterX_mm = NaN;
        tr.SelectedCenterZ_mm = NaN;

        if isempty(thetaSolutions)

            thetaRows = ...
                appendStruct_local(thetaRows,tr);

            continue;
        end

        radii = [thetaSolutions.Radius_mm];

        [~,ibest] = max(radii);

        best = thetaSolutions(ibest);

        tr.SelectedClosureType = best.ClosureType;
        tr.SelectedDiameter_mm = best.Diameter_mm;
        tr.SelectedCenterX_mm = best.CenterX_2D;
        tr.SelectedCenterZ_mm = best.CenterZ_2D;

        thetaRows = ...
            appendStruct_local(thetaRows,tr);

        if isnan(firstClosureTheta)

            firstClosureTheta = theta_deg;
            firstClosureType = best.ClosureType;
        end

        if best.ClosureType=="TentacleFingerCaging"
            nTentacleFinger = nTentacleFinger+1;
        elseif best.ClosureType=="TentacleSelf"
            nSelf = nSelf+1;
        end

        candidateRows = ...
            appendStruct_local(candidateRows,best);

        C3base = ...
            [best.CenterX_2D,0,best.CenterZ_2D];

        for ab = cfg.abduction_angles

            R = rotate_x(ab);

            C3 = (R*C3base')';

            centersVol(end+1,:) = C3; %#ok<AGROW>

            Dvol_list(end+1,1) = ...
                best.Diameter_mm; %#ok<AGROW>
        end

        fprintf( ...
            'theta=%2.0f deg | %-15s | C=[%7.2f,%7.2f] | D=%7.2f mm | loops=%d\n', ...
            theta_deg, ...
            char(best.ClosureType), ...
            best.CenterX_2D, ...
            best.CenterZ_2D, ...
            best.Diameter_mm, ...
            numel(thetaSolutions));
    end

    %% ============================ 5. meta ==============================

    meta = struct();

    meta.cfg = cfg;

    meta.firstClosureTheta_deg = ...
        firstClosureTheta;

    meta.firstClosureType = ...
        firstClosureType;

    meta.diameterDefinition = ...
        "2 * radius of largest inscribed circle; pre-self accepted by mouth<=diameter caging";

    meta.bodyPathDefinition = ...
        "P -> S -> B3 -> D3 -> B2 -> D2 -> B1 -> D1 -> Q";

    if isempty(thetaRows)
        meta.theta_table = table();
    else
        meta.theta_table = struct2table(thetaRows);
    end

    if isempty(candidateRows)
        meta.candidate_table = table();
    else
        meta.candidate_table = struct2table(candidateRows);
    end

    if isempty(allLoopRows)
        meta.all_loop_table = table();
    else
        meta.all_loop_table = struct2table(allLoopRows);
    end

    meta.nSelectedTentacleFinger = nTentacleFinger;
    meta.nSelectedTentacleSelf = nSelf;

    fprintf('\n============================================================\n');
    fprintf('Analysis complete\n');
    fprintf('============================================================\n');

    fprintf('First valid closure theta = ');

    if isfinite(firstClosureTheta)
        fprintf('%.1f deg (%s)\n', ...
            firstClosureTheta, ...
            char(firstClosureType));
    else
        fprintf('none\n');
    end

    fprintf('Selected Tentacle-Finger states = %d\n', ...
        nTentacleFinger);

    fprintf('Selected Tentacle-Self states   = %d\n', ...
        nSelf);

    fprintf('Final 3D candidate points       = %d\n', ...
        size(centersVol,1));

    if ~isempty(Dvol_list)

        fprintf('Equivalent object diameter D = [%.2f, %.2f] mm\n', ...
            min(Dvol_list),max(Dvol_list));

        fprintf('Center X = [%.2f, %.2f] mm\n', ...
            min(centersVol(:,1)), ...
            max(centersVol(:,1)));

        fprintf('Center Z = [%.2f, %.2f] mm\n', ...
            min(centersVol(:,3)), ...
            max(centersVol(:,3)));
    end

    fprintf('============================================================\n');
end

%       mouthWidth <= D_in

function candidates = ...
    findFingerPocketCandidates_local( ...
        tentacleSegs,bodyPath,nDistal, ...
        requireXPositive,excludeRootBodyEdge,maxMouthWidth)

    candidates = struct([]);

    nT = numel(tentacleSegs);
    distalStart = max(1,nT-nDistal+1);

    nBodyEdges = size(bodyPath,1)-1;

    firstBodyEdge = 1;
    if excludeRootBodyEdge
        firstBodyEdge = 2;
    end

    for i = distalStart:nT

        for j = firstBodyEdge:nBodyEdges

            A = tentacleSegs(i).a;
            B = tentacleSegs(i).b;

            C = bodyPath(j,:);
            D = bodyPath(j+1,:);

            [pTent,pBody,gap] = ...
                closestPointsBetweenSegments2D_local(A,B,C,D);

            if ~isfinite(gap)
                continue;
            end

            if isfinite(maxMouthWidth) && gap>maxMouthWidth
                continue;
            end

            pMid = 0.5*(pTent+pBody);

            if requireXPositive && pMid(1)<=0
                continue;
            end

            rr = struct();

            rr.TentacleSegment = i;
            rr.BodyEdge = j;

            rr.TentaclePoint = pTent;
            rr.BodyPoint = pBody;

            rr.ContactPoint = pMid;
            rr.Gap_mm = gap;

            candidates = ...
                appendStruct_local(candidates,rr);
        end
    end
end

function candidates = ...
    findSelfContactCandidates_local( ...
        segs,nDistal,tol,requireXPositive)

    candidates = struct([]);

    n = numel(segs);

    distalStart = ...
        max(1,n-nDistal+1);

    for i = distalStart:n

        for j = 1:i-2

            [pDistal,pEarly,gap] = ...
                closestPointsBetweenSegments2D_local( ...
                    segs(i).a, ...
                    segs(i).b, ...
                    segs(j).a, ...
                    segs(j).b);

            if ~isfinite(gap) || gap>tol
                continue;
            end

            pC = 0.5*(pDistal+pEarly);

            if requireXPositive && pC(1)<=0
                continue;
            end

            rr = struct();

            rr.EarlySegment = j;
            rr.DistalSegment = i;

            rr.EarlyPoint = pEarly;
            rr.DistalPoint = pDistal;

            rr.ContactPoint = pC;
            rr.Gap_mm = gap;

            candidates = ...
                appendStruct_local(candidates,rr);
        end
    end
end

% Tentacle-Finger open-envelope pocket
% loop:
%   pTent -> tentacle back -> P -> finger body -> pBody -> pTent

function [loopPts,ok,diag] = ...
    buildTentacleFingerPocket_local( ...
        link_points,bodyPath,info,cfg)

    loopPts = zeros(0,2);
    ok = false;

    diag = defaultLoopDiag_local();

    i = info.TentacleSegment;
    j = info.BodyEdge;

    if ~isfinite(i) || ~isfinite(j)
        return;
    end

    if i<1 || i>size(link_points,1)-1
        return;
    end

    if j<1 || j>size(bodyPath,1)-1
        return;
    end

    pTent = info.TentaclePoint;
    pBody = info.BodyPoint;

    tentacleBack = link_points(i:-1:1,:);

    if j>=2
        bodyForward = bodyPath(2:j,:);
    else
        bodyForward = zeros(0,2);
    end

    loopPts = [ ...
        pTent; ...
        tentacleBack; ...
        bodyForward; ...
        pBody; ...
        pTent];

    [loopPts,ok,diag] = ...
        validateClosedLoop_local( ...
            loopPts, ...
            info.Gap_mm, ...
            cfg);
end

function [loopPts,ok,diag] = ...
    buildSelfContactLoop_local( ...
        link_points,info,cfg)

    loopPts = zeros(0,2);
    ok = false;

    diag = defaultLoopDiag_local();

    j = info.EarlySegment;
    i = info.DistalSegment;

    if ~isfinite(j) || ...
       ~isfinite(i) || ...
       j<1 || ...
       i<=j+1
        return;
    end

    if i>size(link_points,1)-1
        return;
    end

    if info.Gap_mm > ...
            cfg.selfContactTol_mm+1e-9
        return;
    end

    pC = ...
        0.5*(info.EarlyPoint+info.DistalPoint);

    %   link_points(j+1)
    %      ...
    %   link_points(i)
    loopPts = [ ...
        pC; ...
        link_points(j+1:i,:); ...
        pC];

    [loopPts,ok,diag] = ...
        validateClosedLoop_local( ...
            loopPts, ...
            info.Gap_mm, ...
            cfg);
end

function [P,ok,diag] = ...
    validateClosedLoop_local(P,gap,cfg)

    ok = false;

    diag = defaultLoopDiag_local();

    if isempty(P) || size(P,2)~=2
        P = zeros(0,2);
        return;
    end

    good = ...
        all(isfinite(P),2);

    P = P(good,:);

    if size(P,1)<4
        P = zeros(0,2);
        return;
    end

    keep = [ ...
        true; ...
        vecnorm(diff(P,1,1),2,2)>1e-10];

    P = P(keep,:);

    if size(P,1)<4
        P = zeros(0,2);
        return;
    end

    if norm(P(1,:)-P(end,:))>1e-10
        P(end+1,:) = P(1,:);
    end

    if size(P,1)<4
        P = zeros(0,2);
        return;
    end

    A = ...
        abs(polyarea(P(:,1),P(:,2)));

    diag.Area_mm2 = A;
    diag.ContactSnap_mm = 0.5*gap;

    if ~isfinite(A) || ...
       A<cfg.minLoopArea_mm2

        P = zeros(0,2);
        return;
    end

    if cfg.rejectSelfIntersectingLoop

        hasCross = ...
            closedPolylineHasNonAdjacentIntersection_local(P);

        diag.SelfIntersecting = hasCross;

        if hasCross
            P = zeros(0,2);
            return;
        end
    end

    ok = true;
end

function [Cbest,Rbest,ok,diag] = ...
    largestInscribedCirclePolygon_local(P,cfg)

    Cbest = [NaN NaN];
    Rbest = NaN;
    ok = false;

    diag = struct();

    diag.InitialStep_mm = ...
        cfg.inscribedGridStep_mm;

    diag.FinalStep_mm = NaN;
    diag.NumInsideInitial = 0;

    if size(P,1)<4
        return;
    end

    if norm(P(1,:)-P(end,:))<1e-10
        P0 = P(1:end-1,:);
    else
        P0 = P;
    end

    if size(P0,1)<3
        return;
    end

    xmin = min(P0(:,1));
    xmax = max(P0(:,1));

    ymin = min(P0(:,2));
    ymax = max(P0(:,2));

    step = ...
        cfg.inscribedGridStep_mm;

    if ~isfinite(step) || step<=0
        step = 0.5;
    end

    if xmax-xmin < step
        xs = linspace(xmin,xmax,7);
    else
        xs = xmin:step:xmax;
    end

    if ymax-ymin < step
        ys = linspace(ymin,ymax,7);
    else
        ys = ymin:step:ymax;
    end

    [XX,YY] = meshgrid(xs,ys);

    in = ...
        inpolygon( ...
            XX,YY, ...
            P0(:,1),P0(:,2));

    Q = ...
        [XX(in),YY(in)];

    diag.NumInsideInitial = ...
        size(Q,1);

    if isempty(Q)
        return;
    end

    d = ...
        minDistanceToClosedPolyline_local( ...
            Q,P0);

    [Rbest,kbest] = max(d);

    Cbest = Q(kbest,:);

    if ~isfinite(Rbest) || Rbest<=0
        return;
    end

    currentStep = step;

    for lev = 1:cfg.inscribedRefineLevels

        nextStep = ...
            currentStep / ...
            cfg.inscribedRefineFactor;

        halfWidth = ...
            cfg.inscribedRefineHalfWidthCells * ...
            currentStep;

        xs = ...
            (Cbest(1)-halfWidth): ...
            nextStep: ...
            (Cbest(1)+halfWidth);

        ys = ...
            (Cbest(2)-halfWidth): ...
            nextStep: ...
            (Cbest(2)+halfWidth);

        [XX,YY] = meshgrid(xs,ys);

        in = ...
            inpolygon( ...
                XX,YY, ...
                P0(:,1),P0(:,2));

        Q = ...
            [XX(in),YY(in)];

        if isempty(Q)

            currentStep = nextStep;
            continue;
        end

        d = ...
            minDistanceToClosedPolyline_local( ...
                Q,P0);

        [Rnew,knew] = max(d);

        if isfinite(Rnew) && ...
           Rnew>=Rbest

            Rbest = Rnew;
            Cbest = Q(knew,:);
        end

        currentStep = nextStep;
    end

    diag.FinalStep_mm = currentStep;

    insideFinal = ...
        inpolygon( ...
            Cbest(1), ...
            Cbest(2), ...
            P0(:,1), ...
            P0(:,2));

    ok = ...
        insideFinal && ...
        isfinite(Rbest) && ...
        Rbest>0;
end

function dmin = ...
    minDistanceToClosedPolyline_local(Q,P)

    N = size(Q,1);

    dmin = inf(N,1);

    if size(P,1)<2
        return;
    end

    Pclosed = [P;P(1,:)];

    for e = 1:size(Pclosed,1)-1

        A = Pclosed(e,:);
        B = Pclosed(e+1,:);

        AB = B-A;

        den = dot(AB,AB);

        if den<1e-14

            d = ...
                vecnorm(Q-A,2,2);

        else

            t = ...
                ((Q-A)*AB')/den;

            t = max(0,min(1,t));

            proj = ...
                A+t.*AB;

            d = ...
                vecnorm(Q-proj,2,2);
        end

        dmin = min(dmin,d);
    end
end

function tf = ...
    closedPolylineHasNonAdjacentIntersection_local(P)

    tf = false;

    if norm(P(1,:)-P(end,:))>1e-10
        P = [P;P(1,:)];
    end

    nEdge = size(P,1)-1;

    for i = 1:nEdge

        A = P(i,:);
        B = P(i+1,:);

        for j = i+1:nEdge

            if abs(i-j)<=1
                continue;
            end

            if i==1 && j==nEdge
                continue;
            end

            C = P(j,:);
            D = P(j+1,:);

            if segmentsProperlyIntersect_local( ...
                    A,B,C,D)

                tf = true;
                return;
            end
        end
    end
end

function tf = ...
    segmentsProperlyIntersect_local(A,B,C,D)

    tol = 1e-10;

    o1 = cross2_local(B-A,C-A);
    o2 = cross2_local(B-A,D-A);
    o3 = cross2_local(D-C,A-C);
    o4 = cross2_local(D-C,B-C);

    if ((o1>tol && o2<-tol) || ...
        (o1<-tol && o2>tol)) && ...
       ((o3>tol && o4<-tol) || ...
        (o3<-tol && o4>tol))

        tf = true;
        return;
    end

    tf = ...
        (abs(o1)<=tol && pointOnSegment_local(C,A,B,tol)) || ...
        (abs(o2)<=tol && pointOnSegment_local(D,A,B,tol)) || ...
        (abs(o3)<=tol && pointOnSegment_local(A,C,D,tol)) || ...
        (abs(o4)<=tol && pointOnSegment_local(B,C,D,tol));
end

function z = cross2_local(u,v)

    z = ...
        u(1)*v(2)-u(2)*v(1);
end

function tf = ...
    pointOnSegment_local(P,A,B,tol)

    tf = ...
        P(1)>=min(A(1),B(1))-tol && ...
        P(1)<=max(A(1),B(1))+tol && ...
        P(2)>=min(A(2),B(2))-tol && ...
        P(2)<=max(A(2),B(2))+tol;
end

function [p1,p2,dist] = ...
    closestPointsBetweenSegments2D_local( ...
        a,b,c,d)

    A = [a,0];
    B = [b,0];

    C = [c,0];
    D = [d,0];

    [P1,P2,dist] = ...
        closestPointsBetweenSegments3D_local( ...
            A,B,C,D);

    p1 = P1(1:2);
    p2 = P2(1:2);
end

function [p1,p2,dist] = ...
    closestPointsBetweenSegments3D_local( ...
        a,b,c,d)

    u = b-a;
    v = d-c;
    w = a-c;

    a1 = dot(u,u);
    b1 = dot(u,v);
    c1 = dot(v,v);
    d1 = dot(u,w);
    e1 = dot(v,w);

    den = a1*c1-b1*b1;

    SMALL = 1e-12;

    if den<SMALL

        s = 0;

        if c1>SMALL
            t = e1/c1;
        else
            t = 0;
        end

    else

        s = ...
            (b1*e1-c1*d1)/den;

        t = ...
            (a1*e1-b1*d1)/den;
    end

    s = max(0,min(1,s));
    t = max(0,min(1,t));

    p1 = a+s*u;
    p2 = c+t*v;

    dist = norm(p1-p2);

    [qa,qb,dd] = ...
        endpointSegmentCandidate_local(a,c,d);

    if dd<dist
        p1=qa; p2=qb; dist=dd;
    end

    [qa,qb,dd] = ...
        endpointSegmentCandidate_local(b,c,d);

    if dd<dist
        p1=qa; p2=qb; dist=dd;
    end

    [qb,qa,dd] = ...
        endpointSegmentCandidate_local(c,a,b);

    if dd<dist
        p1=qa; p2=qb; dist=dd;
    end

    [qb,qa,dd] = ...
        endpointSegmentCandidate_local(d,a,b);

    if dd<dist
        p1=qa; p2=qb; dist=dd;
    end
end

function [p,q,d] = ...
    endpointSegmentCandidate_local( ...
        p,A,B)

    AB = B-A;

    den = dot(AB,AB);

    if den<1e-14
        q = A;
    else
        t = dot(p-A,AB)/den;
        t = max(0,min(1,t));
        q = A+t*AB;
    end

    d = norm(p-q);
end

function angles = ...
    computeOctopusAngles_local( ...
        torque, ...
        link_coeffs, ...
        friction_factors, ...
        max_angles)

    angles = zeros(1,13);

    for i = 1:13

        aa = link_coeffs(i,1);
        bb = link_coeffs(i,2);
        cc = link_coeffs(i,3);

        adj_torque = ...
            torque/friction_factors(i);

        cc_adj = ...
            cc-adj_torque;

        disc = ...
            bb^2-4*aa*cc_adj;

        if disc>=0

            r1 = ...
                (-bb+sqrt(disc))/(2*aa);

            r2 = ...
                (-bb-sqrt(disc))/(2*aa);

            valid = [];

            if r1>=0 && ...
               r1<=max_angles(i)

                valid(end+1)=r1; %#ok<AGROW>
            end

            if r2>=0 && ...
               r2<=max_angles(i)

                valid(end+1)=r2; %#ok<AGROW>
            end

            if ~isempty(valid)
                angles(i)=min(valid);
            else
                angles(i)=max_angles(i);
            end

        else

            angles(i)=max_angles(i);
        end
    end
end

function pts = ...
    calculateOctopusLinkPoints2D_local( ...
        P_global,S_global,octopus_angles,len)

    pts = ...
        zeros(length(len)+1,2);

    pts(1,:) = ...
        P_global;

    PS = ...
        S_global-P_global;

    PS_angle = ...
        atan2(PS(2),PS(1));

    current_angle = ...
        PS_angle+95*pi/180;

    for i = 1:length(len)

        current_angle = ...
            current_angle - ...
            octopus_angles(i)*pi/180;

        dx = ...
            len(i)*cos(current_angle);

        dz = ...
            len(i)*sin(current_angle);

        pts(i+1,:) = ...
            pts(i,:)+[dx,dz];

        current_angle = ...
            current_angle+45*pi/180;
    end
end

% polyline -> segment

function segs = ...
    polylineToSegments2D_local(P)

    n = ...
        size(P,1)-1;

    segs = ...
        repmat( ...
            struct( ...
                'a',[0 0], ...
                'b',[0 0]), ...
            n,1);

    for i = 1:n

        segs(i).a = P(i,:);
        segs(i).b = P(i+1,:);
    end
end

function [P_global,S_global,segs,bodyPath,ok] = ...
    buildRingFourbarGeometry2D_local( ...
        beta11,a,b,c,d,l1,l2,l3,l4)

    ok = true;

    P_global = [];
    S_global = [];
    segs = [];
    bodyPath = [];

    beta21 = beta11;
    beta31 = beta11;

    [~,beta13_1,v1] = ...
        calculateBeta12Beta13_local( ...
            beta11,a,b,c,d);

    if ~v1
        ok=false;
        return;
    end

    D1 = [d,l1];

    B1 = ...
        [a*cos(beta11), ...
         a*sin(beta11)+l1];

    C1 = ...
        [d+c*cos(beta13_1), ...
         c*sin(beta13_1)+l1];

    v = B1-C1;

    if norm(v)<1e-12
        ok=false;
        return;
    end

    x1 = v/norm(v);
    y1 = [-x1(2),x1(1)];

    T1 = [ ...
        x1(1),y1(1),C1(1); ...
        x1(2),y1(2),C1(2); ...
        0,0,1];

    [~,beta13_2,v2] = ...
        calculateBeta12Beta13_local( ...
            beta21,a,b,c,d);

    if ~v2
        ok=false;
        return;
    end

    B2loc = ...
        [a*cos(beta21), ...
         a*sin(beta21)+l2];

    C2loc = ...
        [d+c*cos(beta13_2), ...
         c*sin(beta13_2)+l2];

    B2 = applyT_local(T1,B2loc);
    C2 = applyT_local(T1,C2loc);
    D2 = applyT_local(T1,[d,l2]);

    v = B2-C2;

    if norm(v)<1e-12
        ok=false;
        return;
    end

    x2 = v/norm(v);
    y2 = [-x2(2),x2(1)];

    T2 = [ ...
        x2(1),y2(1),C2(1); ...
        x2(2),y2(2),C2(2); ...
        0,0,1];

    [~,beta13_3,v3] = ...
        calculateBeta12Beta13_local( ...
            beta31,a,b,c,d);

    if ~v3
        ok=false;
        return;
    end

    B3loc = ...
        [a*cos(beta31), ...
         a*sin(beta31)+l3];

    C3loc = ...
        [d+c*cos(beta13_3), ...
         c*sin(beta13_3)+l3];

    B3 = applyT_local(T2,B3loc);
    D3 = applyT_local(T2,[d,l3]);
    C3 = applyT_local(T2,C3loc); %#ok<NASGU>

    v = B3-C3;

    if norm(v)<1e-12
        ok=false;
        return;
    end

    x3 = v/norm(v);
    y3 = [-x3(2),x3(1)];

    T3 = [ ...
        x3(1),y3(1),C3(1); ...
        x3(2),y3(2),C3(2); ...
        0,0,1];

    P_global = ...
        applyT_local( ...
            T3,[6,l4+5]);

    S_global = ...
        applyT_local( ...
            T3,[b,7.2]);

    Q = [d,0];

    segPairs = { ...
        Q,D1; ...
        B1,D1; ...
        B1,D2; ...
        D2,B2; ...
        B2,D3; ...
        D3,B3; ...
        B3,S_global; ...
        P_global,S_global};

    segs = ...
        repmat( ...
            struct( ...
                'a',[0 0], ...
                'b',[0 0]), ...
            size(segPairs,1),1);

    for i = 1:size(segPairs,1)

        segs(i).a = ...
            segPairs{i,1};

        segs(i).b = ...
            segPairs{i,2};
    end

    % P -> S -> B3 -> D3 -> B2 -> D2 -> B1 -> D1 -> Q

    bodyPath = [ ...
        P_global; ...
        S_global; ...
        B3; ...
        D3; ...
        B2; ...
        D2; ...
        B1; ...
        D1; ...
        Q];
end

function p = applyT_local(T,pt)

    ph = ...
        T*[pt(1);pt(2);1];

    p = ph(1:2)';
end

function [beta12,beta13,is_valid] = ...
    calculateBeta12Beta13_local( ...
        beta11,a,b,c,d)

    is_valid = true;

    K1 = d/a;
    K2 = d/c;

    K3 = ...
        (a^2-b^2+c^2+d^2)/(2*a*c);

    cb = cos(beta11);
    sb = sin(beta11);

    M = ...
        cb-K1-K2*cb+K3;

    N = ...
        -2*sb;

    P = ...
        K1-(K2+1)*cb+K3;

    disc = ...
        N^2-4*M*P;

    if disc<0

        beta12=NaN;
        beta13=NaN;
        is_valid=false;
        return;
    end

    beta13 = ...
        2*atan2( ...
            -N+sqrt(disc), ...
            2*M);

    K4 = d/b;

    K5 = ...
        (c^2-d^2-a^2-b^2)/(2*a*b);

    Qv = ...
        cb-K1+K4*cb+K5;

    Rv = ...
        K1-(K4-1)*cb+K5;

    disc12 = ...
        N^2-4*Qv*Rv;

    if disc12<0

        beta12=NaN;
        is_valid=false;
        return;
    end

    beta12 = ...
        2*atan2( ...
            -N-sqrt(disc12), ...
            2*Qv);
end

function S = appendStruct_local(S,row)

    if isempty(S)
        S = row;
    else
        S(end+1,1) = row;
    end
end

function rr = emptyLoopSolution_local()

    rr = struct( ...
        'Theta_deg',NaN, ...
        'ClosureType',"", ...
        'CenterX_2D',NaN, ...
        'CenterZ_2D',NaN, ...
        'Radius_mm',NaN, ...
        'Diameter_mm',NaN, ...
        'LoopArea_mm2',NaN, ...
        'ContactGap_mm',NaN, ...
        'MouthToDiameterRatio',NaN, ...
        'TentacleSegment',NaN, ...
        'OtherSegment',NaN, ...
        'BodyEdge',NaN, ...
        'SelfEarlySegment',NaN, ...
        'SelfDistalSegment',NaN, ...
        'FinalSearchStep_mm',NaN);
end

function diag = defaultLoopDiag_local()

    diag = struct();

    diag.Area_mm2 = NaN;
    diag.ContactSnap_mm = NaN;
    diag.SelfIntersecting = false;
end
