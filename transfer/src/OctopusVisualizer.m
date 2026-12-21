classdef OctopusVisualizer
% Shared little-finger geometry, workspace membership tests and plotting utilities.
% Use a common frame for the receiver centres and the little-finger origin.

    methods (Static)

        function config = defineParameters()
            config.a = 3.45;
            config.b = 0.147;
            config.njoints = 22;
            config.jointLim = pi/6;
            config.graspJointNums = 6:22;
            config.numConfigs = length(config.graspJointNums);
            config.nstep = 10;

            rCenter = @(theta) 0.5 * config.a * (exp(config.b * (theta + 2*pi)) + exp(config.b * theta));
            unitLength = zeros(config.njoints, 1);
            for i = 1:config.njoints
                unitLength(i) = sqrt(rCenter((i-1)*pi/6)^2 - ...
                                    2*rCenter((i-1)*pi/6)*rCenter(i*pi/6)*cos(pi/6) + ...
                                    rCenter(i*pi/6)^2);
            end
            config.unitLength = unitLength;
            config.d_min = config.a * (1 + exp(config.b*pi));
        end

        function is_in = isPointInWorkspace(M, origin, centers_mm, RZ_profile_mm)
            Z_min = min(centers_mm(2, :)) + origin(3);
            Z_max = max(centers_mm(2, :)) + origin(3);
            R_max = max(abs(centers_mm(1, :)));
            dist_R = norm(M(1:2) - origin(1:2));

            in_cylinder = (M(3) >= Z_min && M(3) <= Z_max && dist_R <= R_max);

            if ~in_cylinder
                is_in = false;
                return;
            end

            if nargin > 3 && ~isempty(RZ_profile_mm)
                % M_local_z = M(3) - origin(3);

                profile_R = RZ_profile_mm(1, :);
                profile_Z = RZ_profile_mm(2, :);

                try
                    k = convhull(profile_R, profile_Z);
                    boundary_R = profile_R(k);
                    boundary_Z = profile_Z(k);

                    is_in = inpolygon(dist_R, M(3) - origin(3), boundary_R, boundary_Z);
                catch
                    is_in = true;
                end
            else
                is_in = true;
            end
        end

        function [idx_G, idx_Y, idx_R] = classifyPoints(all_M, all_L, origin, res_min, res_max)
            D_min = res_min.d_max_mm;
            D_max = res_max.d_max_mm;
            inD = (all_L >= D_min) & (all_L <= D_max);

            num = size(all_M, 1);
            inMin = false(num, 1); inMax = false(num, 1);

            profile_min = []; profile_max = [];
            if isfield(res_min, 'RZ_profile_mm'), profile_min = res_min.RZ_profile_mm; end
            if isfield(res_max, 'RZ_profile_mm'), profile_max = res_max.RZ_profile_mm; end

            for i = 1:num
                inMin(i) = OctopusVisualizer.isPointInWorkspace(all_M(i,:), origin, res_min.centers_max_mm, profile_min);
                inMax(i) = OctopusVisualizer.isPointInWorkspace(all_M(i,:), origin, res_max.centers_max_mm, profile_max);
            end

            idx_G = inD & inMax;
            idx_Y = inD & inMin & ~inMax;
            idx_R = ~inD | ~inMin;
        end

        function is_in = checkInWorkspace(M, origin, centers_mm, RZ_profile_mm)
            if nargin > 3
                is_in = OctopusVisualizer.isPointInWorkspace(M, origin, centers_mm, RZ_profile_mm);
            else
                is_in = OctopusVisualizer.isPointInWorkspace(M, origin, centers_mm);
            end
        end

        function [R_profile_mm, Z_profile_mm] = generateRZProfile(nGraspJoints, nFreeJoints, config, objectDiameter_mm)
            a = config.a; b = config.b; jointLim = config.jointLim;
            unitLength = config.unitLength; nstep = config.nstep;
            totalJoints = nGraspJoints + nFreeJoints;

            graspArcLength = nGraspJoints * pi/6;
            theta_mid = graspArcLength / 2;
            r_mid = a * exp(b * theta_mid);
            objectCenterOffset = objectDiameter_mm / 20;

            if nFreeJoints == 0
                endPos = [0; 0]; endAngle = 0;
                localOffset = objectCenterOffset + r_mid/10;
                objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
                R_profile_mm = objectCenter(1) * 10;
                Z_profile_mm = objectCenter(2) * 10;
                return;
            end

            objectCenters = []; q = zeros(totalJoints, 1);

            for i = 1:nFreeJoints
                for j = 1:nstep
                    q(i) = j * jointLim / nstep;
                    [endPos, endAngle] = OctopusVisualizer.forwardKinematicWithAngle(q, unitLength, nFreeJoints);
                    localOffset = objectCenterOffset + r_mid/10;
                    objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
                    objectCenters = [objectCenters, objectCenter];
                end
            end
            for i = 1:nFreeJoints
                for j = 1:2*nstep
                    q(i) = jointLim - j * jointLim / nstep;
                    [endPos, endAngle] = OctopusVisualizer.forwardKinematicWithAngle(q, unitLength, nFreeJoints);
                    localOffset = objectCenterOffset + r_mid/10;
                    objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
                    objectCenters = [objectCenters, objectCenter];
                end
            end
            for i = 1:nFreeJoints
                for j = 1:2*nstep
                    q(i) = -jointLim + j * jointLim / nstep;
                    [endPos, endAngle] = OctopusVisualizer.forwardKinematicWithAngle(q, unitLength, nFreeJoints);
                    localOffset = objectCenterOffset + r_mid/10;
                    objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
                    objectCenters = [objectCenters, objectCenter];
                end
            end
            q1 = zeros(totalJoints, 1);
            for i = 1:nFreeJoints
                for j = 1:nstep
                    q1(i) = -j * jointLim / nstep;
                    [endPos, endAngle] = OctopusVisualizer.forwardKinematicWithAngle(q1, unitLength, nFreeJoints);
                    localOffset = objectCenterOffset + r_mid/10;
                    objectCenter = endPos/10 + localOffset * [cos(endAngle + pi/2); sin(endAngle + pi/2)];
                    objectCenters = [objectCenters, objectCenter];
                end
            end

            RZ_temp = unique(objectCenters', 'rows')';
            [~, sortIdx] = sort(RZ_temp(2, :));
            RZ_sorted = RZ_temp(:, sortIdx);
            R_profile_mm = RZ_sorted(1, :) * 10;
            Z_profile_mm = RZ_sorted(2, :) * 10;
        end

        function [endPos, endAngle] = forwardKinematicWithAngle(q, unitLength, nfreejoints)
            temp = eye(3);
            for i = 1:nfreejoints
                current_uL = unitLength(end - i + 1);
                temp = temp * [cos(q(i)) -sin(q(i)) 0; sin(q(i)) cos(q(i)) 0; 0 0 1] * [1 0 0; 0 1 current_uL; 0 0 1];
            end
            endPos = temp(1:2, 3);
            endAngle = atan2(temp(2,1), temp(1,1));
        end

        function is_in = checkPointInWorkspace(M, origin, centers_mm)
             Z_min = min(centers_mm(2, :)) + origin(3);
             Z_max = max(centers_mm(2, :)) + origin(3);
             R_max = max(abs(centers_mm(1, :)));
             dist_R = norm(M(1:2) - origin(1:2));
             is_in = (M(3) >= Z_min && M(3) <= Z_max && dist_R <= R_max);
        end

        function drawSurface(origin, RZ_mm, color, alpha, label)
            if isempty(RZ_mm), return; end
            R = RZ_mm(1,:)/10; Z = RZ_mm(2,:)/10; pts = [];
            for i = 1:length(R)
                for ang = 0:10:350
                    pts = [pts; R(i)*cosd(ang)*10, R(i)*sind(ang)*10, Z(i)*10];
                end
            end
            pts = pts + origin;
            try
                K = convhull(pts(:,1), pts(:,2), pts(:,3), 'Simplify', true);
                trisurf(K, pts(:,1), pts(:,2), pts(:,3), 'FaceColor', color, 'FaceAlpha', alpha, 'EdgeColor', 'none', 'DisplayName', label);
            catch
            end
        end

function drawMatchedPalmSkeleton(excludeList)
            % drawMatchedPalmSkeleton(excludeList)
            if nargin < 1, excludeList = {}; end

            pos_T    = [11.25, 26.96, -68.48];
            pos_I    = [0, 16.5, 0];
            pos_M    = [0, 0, 0];
            pos_R    = [0, -15, 0];
            pos_O    = [0, -35.06, 0];
            pos_add1 = [8, -10, -68.48];
            pos_add2 = [4, -30, -40];

            hold on;

            pts = [pos_T; pos_I; pos_M; pos_R; pos_O; pos_add2; pos_add1];
            patch('Faces', 1:7, 'Vertices', pts, ...
                  'FaceColor', [0.8, 0.8, 0.8], 'FaceAlpha', 0.1, ...
                  'EdgeColor', 'none', 'HandleVisibility', 'off');

            lw = 1.2;
            plot3([pos_T(1), pos_I(1), pos_M(1), pos_R(1), pos_O(1)], ...
                  [pos_T(2), pos_I(2), pos_M(2), pos_R(2), pos_O(2)], ...
                  [pos_T(3), pos_I(3), pos_M(3), pos_R(3), pos_O(3)], ...
                  'k--', 'LineWidth', lw, 'HandleVisibility', 'off');
            plot3([pos_T(1), pos_add1(1), pos_add2(1), pos_O(1)], ...
                  [pos_T(2), pos_add1(2), pos_add2(2), pos_O(2)], ...
                  [pos_T(3), pos_add1(3), pos_add2(3), pos_O(3)], ...
                  'k--', 'LineWidth', lw, 'HandleVisibility', 'off');

            all_pts = {pos_T, 'T'; pos_I, 'I'; pos_M, 'M'; pos_R, 'R'; pos_O, 'O'};

            for i = 1:size(all_pts, 1)
                pt_coord = all_pts{i, 1};
                pt_label = all_pts{i, 2};

                if ~any(strcmp(pt_label, excludeList))
                    scatter3(pt_coord(1), pt_coord(2), pt_coord(3), 30, [0 0 0], 'filled', 'HandleVisibility', 'off');
                end
            end
        end
    end
end