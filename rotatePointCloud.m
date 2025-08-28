function [rotatedPtCloud, angle_to_Y, P1] = rotatePointCloud(PTCLOUD, angle, matchY)  

    x = PTCLOUD.Location(:,1);
    y = PTCLOUD.Location(:,2);
    z = PTCLOUD.Location(:,3);
    angle_to_Y = 0;
    % Find point with min X and point with max Y
    [~, idx_min_x] = min(x);
    [~, idx_max_y] = max(y);
    
    P1 = [x(idx_min_x), y(idx_min_x)];  % Point with min X
    P2 = [x(idx_max_y), y(idx_max_y)];  % Point with max Y
    
    % Compute angle between direction and Y-axis (0,1)
    if matchY == true
        direction = P2 - P1;
        angle_to_Y = atan2(direction(1), direction(2));  % x then y
        angle = angle_to_Y + deg2rad(angle);
    else
        angle = deg2rad(angle);
        angle_to_Y = angle;
    end
    
    % Rotate all points around P1
    x_shifted = x - P1(1);
    y_shifted = y - P1(2);
    % x_shifted = x - P1(1) - (P2(1) - P1(1));
    % y_shifted = y - P1(2) - (P2(2) - P1(2));


    % Rotation matrix (rotate so direction aligns with Y-axis)
    R_m = [cos(angle), -sin(angle);
         sin(angle),  cos(angle)];
    
    rotated_xy = R_m * [x_shifted'; y_shifted'];
    
    x_rot = rotated_xy(1,:)' + P1(1);  % shift back if needed
    y_rot = rotated_xy(2,:)' + P1(2);
    
    rotatedPtCloud = pointCloud([x_rot, y_rot, z]);
    
    
    % Plot for visual confirmation
    figure;
    subplot(1,2,1);
    scatter(x, y, 1, z); axis equal; title('Original'); colorbar;
    
    subplot(1,2,2);
    scatter(x_rot, y_rot, 1, z); axis equal; title('Rotated to Align with Y-axis'); colorbar;
end