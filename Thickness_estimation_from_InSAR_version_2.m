%% Landslide Thickness Variation Estimation from Synthetic InSAR Data
%% GO STEP BY STEP, CHECK THE DATASETS BEFORE, THE SOFTWARE WORKS GOOD
clear all;
close all;
clc;

%%
% Grosotto
% insar_Data = ["G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\800.csv"; 
%               "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\274.csv"; 
%               "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\271.csv"];

%Masuccio
% insar_Data = ["G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\800_32632_rotated.csv"; 
%               "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\274_32632_rotated.csv"; 
%               "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\271_32632_rotated.csv"];

%Masuccio_new
insar_Data = ["G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\800_rotated.csv"; 
              "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\274_rotated.csv";
              "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Test_thickness_estimation\Thikness_from_InSAR\271_rotated.csv"];


% Alcoy
% insar_Data = ["G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Alcoy_Spain\gis\shape\csv\846_small_rotated_new.csv"; 
%               "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Alcoy_Spain\gis\shape\csv\226_small_rotated_new.csv"; 
%               "G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Alcoy_Spain\gis\shape\csv\845_small_rotated_new.csv"];

%[A,R] = readgeoraster("G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\ARPA_Lombardia\3D_Model\Grosotto\Grosotto_Filled_3_cut.tif","OutputType","double");
[A,R] = readgeoraster("G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\ARPA_Lombardia\3D_Model\Masuccio\DTM_Masuccio_RS3_Filled_Clipped.tif","OutputType","double");
%[A,R] = readgeoraster("G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\ARPA_Lombardia\3D_Model\DTM_Masuccio_Filled_Rotated_2.tif","OutputType","double");
% [A,R] = readgeoraster("G:\Il mio Drive\Dottorato\UPGRADE\Case_Studies\Alcoy_Spain\DTM_2_Clipped_32630_rotated_filled.tif","OutputType","double");

data{1} = readtable(insar_Data(1),'ReadVariableNames', true);
data{2} = readtable(insar_Data(2),'ReadVariableNames', true);
data{3} = readtable(insar_Data(3),'ReadVariableNames', true);

%%
% Parameters
f = 0.1;                % Basal friction coefficient [0,1]
% Rockslides, debris flows               0.01 – 0.3    Very low for wet, fast-moving slides; higher for dry or cohesive materials.
% Frictional basal resistance (tan(ϕ)    0.1 – 0.7     Matches basal friction angle ϕ from 6° to \~35°.                           
% Model tuning (inverse problem)         10^{-3} – 1   Often treated as a regularization or calibration parameter.                
x_num = 100;             % Horizontal
y_num = 100;             % Vertical
g = 9.81;               % Gravitational acceleration (m/s^2)

% % Get the actual coordinate ranges from your data
x_min = min([min(data{1}.easting), min(data{2}.easting)]);
x_max = max([max(data{1}.easting), max(data{2}.easting)]);
y_min = min([min(data{1}.northing),min(data{2}.northing)]);
y_max = max([max(data{1}.northing),max(data{2}.northing)]);

%Get the actual coordinate ranges from your data
% x_min = min([min(data{1}.X), min(data{2}.X)]);
% x_max = max([max(data{1}.X), max(data{2}.X)]);
% y_min = min([min(data{1}.Y),min(data{2}.Y)]);
% y_max = max([max(data{1}.Y),max(data{2}.Y)]);

xsize = (x_max - x_min);
ysize = (y_max - y_min);

% Calculate spatial resolution
dx = xsize / (x_num - 1);
dy = ysize / (y_num - 1);

% Create coordinate system
x = linspace(x_min, x_max, x_num);
y = linspace(y_min, y_max, y_num);
[X, Y] = meshgrid(x, y);
Y = flip(Y);

%% Initialize Thickness Field using a DTM

x_step = (R.XWorldLimits(2)-R.XWorldLimits(1))./x_num-1;
y_step = (R.YWorldLimits(2)-R.YWorldLimits(1))./y_num-1;
x_R = R.XWorldLimits(1)+1./2*x_step:x_step:R.XWorldLimits(2)+1./2*x_step;
y_R = R.YWorldLimits(1)+1./2*y_step:y_step:R.YWorldLimits(2)+1./2*y_step;

Y_R = zeros(1,y_num.*x_num);
X_R = zeros(1,y_num.*x_num);
HEIGHT = zeros(1,y_num.*x_num);
h = zeros(y_num,x_num);

s_x = floor(size(A,2)/x_num);
s_y = floor(size(A,1)/y_num);

n = 1;
for i = 1:y_num
    for j = 1:x_num
        Y_R(n)=y_R(i);
        X_R(n)=x_R(j);
        index_y = 1+(i-1).*s_y;
        index_x = 1+(j-1).*s_x;
        if A(index_y,index_x)<=0
            h(i,j)=-1;
            HEIGHT(n) = -1;
        else
            h(i,j)=A(index_y,index_x);
            HEIGHT(n) = A(index_y,index_x);
        end
        n=n+1;
    end
end

Y_R = flip(Y_R);

ptCloud = pointCloud([X_R',Y_R', HEIGHT']);

figure()
pcshow(ptCloud,"Markersize",40)

%% Calculate velocity components (SCOMPOSITION) 

% n is the timesteps, using this ciycle we are already in "for n =
% time_steps"
move = 28; % This variable is the column where starts the displacement data i

for i = 1:size(data,2)
    for n = 1:(size(data{i},2)-move)
        date_temp = data{1}.Properties.VariableNames{n+move};
        modifiedStr_temp = strrep(date_temp, 'x', '');
        dateArray{i}(n) = datetime(modifiedStr_temp, 'InputFormat', 'yyyyMMdd');
    end
end

%%
% for n = 1:(size(data{1},2)-move)
%     date_temp = data{1}.Properties.VariableNames{n+move};
%     modifiedStr_temp = strrep(date_temp, 'x', '');
%     dateArray_1(n) = datetime(modifiedStr_temp, 'InputFormat', 'yyyyMMdd');
% end
% for n = 1:(size(data{2},2)-move)
%     date_temp = data{2}.Properties.VariableNames{n+move};
%     modifiedStr_temp = strrep(date_temp, 'x', '');
%     dateArray_2(n) = datetime(modifiedStr_temp, 'InputFormat', 'yyyyMMdd');
% end
% 
% for n = 1:(size(data{3},2)-move)
%     date_temp = data{3}.Properties.VariableNames{n+move};
%     modifiedStr_temp = strrep(date_temp, 'x', '');
%     dateArray_3(n) = datetime(modifiedStr_temp, 'InputFormat', 'yyyyMMdd');
% end

%% HERE CHECK THE DIMENSION, CHOOSE THE SMALLER
% for i = 1:size(data,2)
%     data_small_temp(i) = size(data{i},2); 
% end
% 
% data_smallest = data{data_small_temp == min(data_small_temp)};
% % data_smallest = data{3};
% 
% logical_idx = not(data_small_temp == min(data_small_temp));
% 
% m = 1;
% for i = 1:size(logical_idx,2)
%     if logical_idx(i) == 1
%         dateArray_other{i} = dateArray{i};
%         compare_data{m} = dateArray_other{i};
%         m = m+1;
%     end
% end

% Find the smallest dataset
for i = 1:size(data,2)
    data_small_temp(i) = size(data{i},2);
end
data_smallest = data{data_small_temp == min(data_small_temp)};

% Create logical index for non-smallest datasets
logical_idx = not(data_small_temp == min(data_small_temp));

% Build compare_data array using logical indexing
compare_data = dateArray(logical_idx);

% Find the index of the smallest dataset
smallest_idx = find(data_small_temp == min(data_small_temp), 1);

%% Inizialize thikness and vz
nt  = calculate_nt(data_smallest, move);
total_d = 0;
h_initial = h;
h_new = h;
vz = zeros(y_num, x_num);
vz_thickness = zeros(y_num, x_num);
th_size = size(data_smallest,2)-move;
thickness_evolution = zeros(y_num, x_num, th_size);
area = zeros(1,size(data_smallest,2)-move);
N = x_num * y_num;
A = sparse(N, N);
final_thickness = 0;
nn = size(data_smallest,2)-(move+1);

for n = (move+1):size(data_smallest,2)
    total_d = total_d +1;
    LOS_disp = data_smallest(:,n);

    [dt, dateValue] = calculate_dt(data_smallest, n);
    
    % idx_1 = search_closest(dateValue,compare_data{1});
    % idx_2 = search_closest(dateValue,compare_data{2});
    % % idx_1 = search_closest(dateValue,dateArray_1);
    % % idx_2 = search_closest(dateValue,dateArray_2);
    % 
    % idx = [idx_1+move, n, idx_2+move]; %% THIS MUST CHANGE WHEN YOU CHANGE THE SOURCE DATA
    idx = [];
    compare_idx = 1;
    
    for i = 1:length(logical_idx)
        if logical_idx(i) == 1
            % This is a non-smallest dataset
            current_idx = search_closest(dateValue, compare_data{compare_idx});
            idx = [idx, current_idx + move];
            compare_idx = compare_idx + 1;
        else
            % This is the smallest dataset
            idx = [idx, n];
        end
    end

    [v_x, v_y, v_z] = calculate_slope_velocity_smoothing_version_2(data, 270, 30, x, y, idx, 40); % SCOMPOSITION
    vx = +v_x/dt; vy = -v_y/dt; vz = v_z/dt;
    vy = zeros(y_num, x_num);

    [interior_mask, moving_mask] = moving_area_detection(vx,vy);
    n_interior = sum(interior_mask(:));
    area(n-move) = n_interior*x_num*y_num;

    % SURFACE EVOLUTION
    % Compute thickness rate of change and update
    for i = 2:y_num-1  % Skip boundaries
        for j = 2:x_num-1
           
            if ~interior_mask(i,j)
                vx(i,j) = 0; 
                vy(i,j) = 0;  
            end
           
            % Terms from vx variations
            if isnan(vy(i,j))
                vy(i,j) = 0;
            end
            if isnan(vx(i,j))
                vx(i,j) = 0;
            end
            
            term1_y = (f * vy(i,j) / (2*dx)) * (h(i-1,j) - h(i+1,j));
            term2_y = f * ((vy(i+1,j) - vy(i-1,j)) / (2*dx)) * h(i,j);
            
            % Terms from vy variations 
            term1_x = (f * vx(i,j) / (2*dy)) * (h(i,j-1) - h(i,j+1));
            term2_x = f * ((vx(i,j+1) - vx(i,j-1)) / (2*dy)) * h(i,j);
            
            % Vz estimation
            vz(i,j) = (term1_x - term2_x) - (term1_y - term2_y);
            if isnan(vz(i,j))
                vz(i,j) = 0;
            end
            % Update thickness
            h_new(i,j) = h(i,j) - dt * vz(i,j)/1000;% we are in mm
        end
    end
    
    % Apply boundary conditions (zero gradient)
    h_new(:,1) = h_initial(:,1);      % Left boundary
    h_new(:,end) = h_initial(:,end); % Right boundary
    h_new(1,:) = h_initial(1,:);      % Bottom boundary
    h_new(end,:) = h_initial(end,:); % Top boundary

    h = h_new; 

    thickness_evolution(:,:,n-move) = h_new;
    %vz_thickness = vz_thickness + vz/1000;
    %total_d = total_d+dt;
    
    % LANDSLIDE THICKNESS ESTIMATION
    % [hf_optimal, f_optimal, alpha_optimal] = thickness_from_SAR(vx, vy, vz, dx, dy, interior_mask);
    % hf_optimal = flip(hf_optimal); f_optimal = flip(f_optimal);
    % temp_thickness = hf_optimal / f_optimal *dt;
    % %temp_thickness = smooth_thickness(temp_thickness);
    % final_thickness = final_thickness + temp_thickness/1000;

    if mod(total_d, 25) == 0
        fprintf('Time step %d/%d completed\n', total_d, nn);
    end
end

moving_area = mean(area)/1000000; %km2
fprintf('Moving Area %d km2 \n', moving_area);

calc_indices = find(interior_mask(:));

%%
% % Plot Calculation masks
figure()
mask_display = zeros(y_num, x_num);
mask_display(moving_mask) = 1;           % Moving area in blue
mask_display(interior_mask) = 2;         % Interior points in red
imagesc(x, flip(y), mask_display);
colormap(gca, [1 1 1; 0 0 1; 1 0 0]);   % White, Blue, Red
title('Calculation Domains');
xlabel('Easting (m)');
ylabel('Northing (m)');
axis equal tight;

%%

% Define custom diverging colormap (Red → Yellow → Green → Light Blue → Blue)
custom_cmap = [
    0.6 0   0;    % Dark Red
    1   0   0;    % Red
    1   1   0;    % Yellow
    0   1   0;    % Green
    0   1   1;    % Light Blue
    0   0   1;    % Blue
    0   0   0.6   % Dark Blue
];

% Interpolate to 256-color smooth gradient
custom_colormap = interp1(linspace(0, 1, size(custom_cmap, 1)), custom_cmap, linspace(0, 1, 256));

% Plot vx 
figure;
subplot(1, 2, 1);
imagesc(x, y, vx);
axis image; axis xy;
colormap(custom_colormap);
colorbar;
title('vx - Downslope Velocity (m/s)');
xlabel('Easting'); ylabel('Northing');
% Add quiver plot on top
% hold on;
% % Downsample the vectors for clearer visualization
% skip = 5; % Adjust this value based on your data density
% quiver(x(1:skip:end), y(1:skip:end),...
%        vx(1:skip:end,1:skip:end), vy(1:skip:end,1:skip:end),...
%        'k', 'LineWidth', 1, 'AutoScale', 'on', 'AutoScaleFactor', 0.8);
% hold off;

% Plot vy
subplot(1, 2, 2);
imagesc(x, y, vy);
axis image; axis xy;
colormap(custom_colormap);
colorbar;
title('vy - Vertical Velocity (m/s)');
xlabel('Easting'); ylabel('Northing');

%% Thickness estimation
% log(D) = 0.44.*log(A)-1.18
A = mean(area);

D = exp(0.44.*log(A)-1.18);

% Accordin to A. Simoini et al (2013) if the geometry is unknown, for
% Appeninic landslides we can use the formula:
W = exp(0.42.*log(A)+1.13);

fprintf('estimated landlide thickness method for circular geometry: %.2f [m]\n', D);
fprintf('estimated landlide thickness method for unknown geometry: %.2f [m]\n', W);

%% Visualization
figure('Position', [100, 100, 1200, 800]);

% Plot Initial velocity field
subplot(1,2,1);
contourf(X, Y, vx, 20, 'LineStyle', 'none');
colorbar;
title('Initial Velocity Field (vx) [mm/year]');
xlabel('Distance (m)'); ylabel('Width (m)');
hold on;
quiver(X(1:5:end,1:10:end), Y(1:5:end,1:10:end), ...
       vx(1:5:end,1:10:end), vy(1:5:end,1:10:end), 'k', 'AutoScale', 'on');

% Plot Initial velocity field
subplot(1,2,2);
contourf(X, Y, vy, 20, 'LineStyle', 'none');
colorbar;
title('Initial Velocity Field (vy) [mm/year]');
xlabel('Distance (m)'); ylabel('Width (m)');
hold on;
quiver(X(1:5:end,1:10:end), Y(1:5:end,1:10:end), ...
       vx(1:5:end,1:10:end), vy(1:5:end,1:10:end), 'k', 'AutoScale', 'on');

%%
figure()
% Plot Initial thickness
subplot(2,2,1);
contourf(X, Y, h_initial, 20, 'LineStyle', 'none');
colorbar;
title('Initial Thickness [m]');
xlabel('Distance (m)'); ylabel('Width (m)');

% Plot Final thickness
subplot(2,2,2);
contourf(X, Y, h, 20, 'LineStyle', 'none');
colorbar;
title('Final Thickness [m]');
xlabel('Distance (m)'); ylabel('Width (m)');

% Plot Thickness change
subplot(2,2,3);
thickness_change = h - h_initial;
contourf(X, Y, flip(thickness_change), 20, 'LineStyle', 'none');
colorbar;
title('Thickness Change [m]');
xlabel('Distance (m)'); ylabel('Width (m)');
%clim([-0.15,0.15])

% Plot Velocity divergence (related to thickness change)
subplot(2,2,4);
[dvx_dx, ~] = gradient(vx, dx, dy);
contourf(X, Y, flip(dvx_dx), 20, 'LineStyle', 'none');  % Negative divergence = thickening
colorbar;
title('Velocity Divergence');
xlabel('Distance (m)'); ylabel('Width (m)'); 

% Add annotations for flow direction and zones
text(0.8*x_num, max(h(:))*0.9, 'SOURCE →', 'FontSize', 10, 'Color', 'blue');
text(0.2*x_num, max(h(:))*0.9, '← RUNOUT', 'FontSize', 10, 'Color', 'red');

%%
% Find location of maximum thickening
[max_thick_increase, max_idx] = max(thickness_change(:));
[max_j, max_i] = ind2sub(size(thickness_change), max_idx);
fprintf('Maximum thickening occurs at x = %.0f m, y = %.0f m\n', ...
        x(max_i), y(max_j));
fprintf('Maximum thickness change: %.0f m\n', ...
        thickness_change(max_j, max_i));

%% Section profile
% Also plot intermediate profiles to show evolution
time_snapshots = [round(th_size/4), round(th_size/2), round(3*th_size/4)];

% Define your oblique section (example coordinates - adjust these)
% % Grosotto
% x_start = x(5);   y_start =y(10);      % Start point
% x_end = x(30);   y_end = y(30);       % End point (diagonal example)

% % Mausuccio
% x_start = x(35);   y_start =y(70);      % Start point
% x_end = x(end);   y_end = y(40);       % End point (diagonal example)

% Alcoy
x_start = x(15);   y_start =y(43);      % Start point
x_end = x(end);   y_end = y(43);       % End point (diagonal example)

% lims = [x_start x_end y_start y_end];
% First create the 3D surface plot
figure;
[X, Y] = meshgrid(x, y);
surf(X, Y, h, 'EdgeColor', 'none');  % Transpose h if needed to match dimensions
colormap(parula);
colorbar;
title('Final Elevation with Oblique Section');
xlabel('X Position');
ylabel('Y Position');
zlabel('Elevation');
hold on;

% Plot the oblique section line in 3D space
% (Using the same line definition as before)
x_line = linspace(x_start, x_end, 100);
y_line = linspace(y_start, y_end, 100);
z_line = interp2(X, Y, h, x_line, y_line);  % Get elevation along line

% Plot thick red line for the section
plot3(x_line, y_line, z_line, 'r-', 'LineWidth', 3);

% Add markers at start/end points
plot3(x_start, y_start, interp2(X, Y, h, x_start, y_start), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
plot3(x_end, y_end, interp2(X, Y, h, x_end, y_end), 'ko', 'MarkerSize', 10, 'MarkerFaceColor', 'k');

% Adjust view for better visualization
view(-30, 30);  % Adjust viewing angle
axis tight;
grid on;

%%
% Create distance vector along the line
line_length = sqrt((x_end-x_start)^2 + (y_end-y_start)^2);
s = linspace(0, line_length, length(x));  % Distance along line

% Create grid of points along the line
x_line = linspace(x_start, x_end, length(x));
y_line = linspace(y_start, y_end, length(x));

% Initialize arrays for thickness profiles
h_snapshots_line = zeros(length(x_line), length(time_snapshots));

% Initial profile
h_initial_line = interp2(X, Y, h_initial, x_line, y_line);

% Final profile
h_final_line = interp2(X, Y, h, x_line, y_line);

% Snapshots
for i = 1:length(time_snapshots)
    snapshot = squeeze(thickness_evolution(:,:,time_snapshots(i)));
    h_snapshots_line(:,i) = interp2(X, Y, snapshot, x_line, y_line);
end

% Plotting
figure;
subplot(2,1,1)
% plot(s(3:end-2), h_initial_line(3:end-2), 'b--', 'LineWidth', 2);
% hold on;
% plot(s(3:end-2), (h_final_line(3:end-2) - h_initial_line(3:end-2))*1000+h_initial_line(3:end-2), 'r-', 'LineWidth', 2);
plot(s, h_initial_line, 'b--', 'LineWidth', 2);
hold on;
plot(s, (h_final_line - h_initial_line)*1+h_initial_line, 'r-', 'LineWidth', 2);
%plot(s, h_final_line, 'r-', 'LineWidth', 2);

colors_snap = {'g:', 'm:', 'c:'};
legends = {'Initial', 'Final'};
%%
for i = 1:length(time_snapshots)
    plot(s, (h_snapshots_line(:,i)'-h_initial_line)*1+h_initial_line, colors_snap{i}, 'LineWidth', 1.5);
    %plot(s, h_snapshots_line(:,i), colors_snap{i}, 'LineWidth', 1.5);
    legends{end+1} = sprintf('t = %.0f d', time_snapshots(i)*dt);
end

xlabel('Distance along section [m]');
ylabel('Thickness [m]');
legend(legends);
title('Thickness profile along oblique section');
%axis equal

subplot(2,1,2)
plot(s, (h_final_line - h_initial_line), 'LineWidth', 2);
title('Thickness difference along oblique section');
xlabel('Distance along section [m]');
ylabel('Thickness difference [m]');

%% THICKNESS ESTIMATION FROM SAR

% [hf_optimal, f_optimal, alpha_optimal] = thickness_from_SAR(vx_2thick, vy_2thick, vz_thickness, dx, dy, interior_mask);
% hf_optimal = flip(hf_optimal); f_optimal = flip(f_optimal);
% temp_thickness = hf_optimal / f_optimal;
% 
% thickness = smooth_thickness(temp_thickness);
%thickness = temp_thickness;
thickness = final_thickness;

t_line = interp2(X, Y, thickness, x_line, y_line);

% Plot results
figure('Position', [100, 100, 1200, 800]);

% Thickness map
subplot(2, 3, 1);
imagesc(X(1,:)/1000, Y(:,1)/1000, thickness);
colorbar;
title('Estimated Thickness (m)');
xlabel('Distance (km)');
ylabel('Distance (km)');
axis equal tight;

% Surface velocity magnitude
subplot(2, 3, 2);
vel_mag = sqrt(vx.^2 + vy.^2);
imagesc(X(1,:)/1000, Y(:,1)/1000, flip(vel_mag));
colorbar;
title('Surface Velocity Magnitude (mm/year)');
xlabel('Distance (km)');
ylabel('Distance (km)');
axis equal tight;

% Elevation change
subplot(2, 3, 3);
imagesc(X(1,:)/1000, Y(:,1)/1000, flip(vz));
colorbar;
title('Elevation Change Rate (mm/year)');
xlabel('Distance (km)');
ylabel('Distance (km)');
axis equal tight;

% Velocity vectors
subplot(2, 3, 4);
skip = 3; % Plot every 3rd vector
quiver(X(1:skip:end,1:skip:end)/1000, Y(1:skip:end,1:skip:end)/1000, ...
       vx(1:skip:end,1:skip:end), vy(1:skip:end,1:skip:end), 'k');
title('Surface Velocity Vectors');
xlabel('Distance (km)');
ylabel('Distance (km)');
axis equal tight;

% Cross-section through maximum thickness
subplot(2, 3, 5);
[~, max_idx] = max(thickness(:));
[max_i, max_j] = ind2sub(size(thickness), max_idx);
plot(s/1000, (h_initial_line-t_line)/1000, 'b-', 'LineWidth', 2); hold on;
plot(s/1000, h_initial_line/1000, 'r-', 'LineWidth', 2); 
title('Thickness Profile (through maximum)');
xlabel('Distance (km)');
ylabel('Thickness (km)');
grid on;
axis equal;
hold off;

% Thickness histogram
subplot(2, 3, 6);
thick_nonzero = thickness(thickness > 0.01);
histogram(thick_nonzero, 20);
title('Thickness Distribution');
xlabel('Thickness (m)');
ylabel('Frequency');
grid on;

sgtitle('Landslide Thickness Estimation Results');


%Plot Calculation masks
figure()
mask_display = zeros(y_num, x_num);
mask_display(moving_mask) = 1;           % Moving area in blue
mask_display(interior_mask) = 2;         % Interior points in red
imagesc(x, y, mask_display);
colormap(gca, [1 1 1; 0 0 1; 1 0 0]);   % White, Blue, Red
title('Calculation Domains');
xlabel('Easting (m)');
ylabel('Northing (m)');
axis equal tight;

%% EXPORT FOR RS3
h_export = h_initial - h_new;
%X_f = flip(X);
Y_f = Y;
h_f = flip(h_initial);
%%

% MASUCCIO
PTCLOUD = pointCloud([X(:) Y_f(:) h_initial(:)]);
X_distance = min(X(:)) + xsize/2;
Y_distance = min(Y(:)) + ysize/2;
rotationAngles = [0 0 0];
% X_distance = min(X(:));
% Y_distance = min(Y(:));
% rotationAngles = [0 0 0];
translation = [0 0 0];
tform = rigidtform3d(rotationAngles,translation);
ptCloudOut_2 = pctransform(PTCLOUD,tform);
[rotatedPtCloud, angle_to_Y, P1] = rotatePointCloud(ptCloudOut_2, 0, false); 
PTCLOUD_R = rotatedPtCloud;
%second traslation
translation = [0 0 0];
tform = rigidtform3d(rotationAngles,translation);
PTCLOUD_R_2 = pctransform(PTCLOUD_R,tform);

% ALCOY
% PTCLOUD = pointCloud([X(:) Y_f(:) h_initial(:)]);
% X_distance = min(X(:)); %- xsize/2
% Y_distance = min(Y(:)); %+ ysize/2
% rotationAngles = [0 0 0];
% translation = [0 0 0];
% tform = rigidtform3d(rotationAngles,translation);
% ptCloudOut_2 = pctransform(PTCLOUD,tform);
% [rotatedPtCloud, angle_to_Y, P1] = rotatePointCloud(ptCloudOut_2, 0, false); 
% PTCLOUD_R = rotatedPtCloud;
% %second traslation
% translation = [0 0 0];
% tform = rigidtform3d(rotationAngles,translation);
% PTCLOUD_R_2 = pctransform(PTCLOUD_R,tform);


% figure
% pcshow(PTCLOUD)
% xlabel('X')
% ylabel('Y')
% zlabel('Z')
% 
% figure
% pcshow(PTCLOUD_R)
% xlabel('X')
% ylabel('Y')
% zlabel('Z')

%
%%
X_T = X(:); Y_T = Y_f(:); Z_T = h_f(:);
%X_T = PTCLOUD_R_2.Location(:,1); Y_T = PTCLOUD_R_2.Location(:,2); Z_T = PTCLOUD_R_2.Location(:,3);
Tls = ["ID" "X" "Y" "Z" "H_disp"];
id = (1:length(Z_T(:)))';
%T = [id X_T Y_T+10420 Z_T+200 h_export(:)];
T = [id X_T+8320 Y_T+4500 Z_T+2000 flip(h_export(:))];
T_c = T(isfinite(T(:,5)), :);
T_c = T_c(T_c(:,5)>-5,:);
T_f = T_c(isfinite(T_c(:, 4)), :);
writematrix(Tls,'Masuccio_Scomposition_rotated.csv','Delimiter',';')
writematrix(T_f,'Masuccio_Scomposition_rotated.csv','WriteMode','append','Delimiter',';')

%% FUNCTIONS
function final_thickness = smooth_thickness(thickness)
    % Set all boundary pixels to zero (1-pixel wide boundary)
    thickness([1 end], :) = 0;  % Top and bottom rows
    thickness(:, [1 end]) = 0;  % Left and right columns
    
    % Optional: Set negative values to zero
    thickness(thickness < 0) = 0;
    
    sigma = 2.5;       % Smoothing strength (adjust as needed)
    kernel_size = 15;  % Must be odd number
    
    if exist('imgaussfilt', 'file')
        % Method 1: Using Image Processing Toolbox
        % Pad with zeros before smoothing to maintain boundary condition
        pad_size = floor(kernel_size/2);
        padded = padarray(thickness, [pad_size pad_size], 0);
        
        % Apply Gaussian smoothing
        smoothed = imgaussfilt(padded, sigma, 'FilterSize', kernel_size);
        
        % Remove padding
        final_thickness = smoothed(pad_size+1:end-pad_size, pad_size+1:end-pad_size);
        
    else
        % Method 2: Manual convolution
        [x, y] = meshgrid(-(kernel_size-1)/2:(kernel_size-1)/2, -(kernel_size-1)/2:(kernel_size-1)/2);
        kernel = exp(-(x.^2 + y.^2)/(2*sigma^2));
        kernel = kernel/sum(kernel(:));
        
        % Zero-padded convolution
        padded = padarray(thickness, [(kernel_size-1)/2 (kernel_size-1)/2], 0);
        final_thickness = conv2(padded, kernel, 'valid');
    end
    
    % Re-apply boundary conditions (in case of floating-point errors)
    final_thickness([1 end], :) = 0;
    final_thickness(:, [1 end]) = 0;
    
    % Ensure non-negativity
    final_thickness = max(final_thickness, 0);
    
    % figure;
    % subplot(1,2,1); imagesc(thickness); axis equal; title('Original'); colorbar;
    % subplot(1,2,2); imagesc(final_thickness); axis equal; title('Smoothed'); colorbar;
end 


function closestIndex = search_closest(date_input,dateArray)
    % Calculate the absolute differences
    differences = abs(dateArray - date_input);
    
    % Find the index of the closest date
    [~, closestIndex] = min(differences);
end

function [interior_mask, moving_mask] = moving_area_detection(vx,vy)
    %% Moving area detection
    % Calculate velocity magnitude and define moving area more precisely
    velocity_magnitude = sqrt(vx.^2 + vy.^2);

    % Use adaptive threshold based on velocity statistics
    velocity_std = std(velocity_magnitude(:), 'omitnan');
    velocity_mean = mean(velocity_magnitude(:), 'omitnan');
    %movement_threshold = velocity_mean + 0* velocity_std; % More robust threshold
    movement_threshold = -100;

    % Create moving area mask
    moving_mask = (velocity_magnitude > movement_threshold) & ~isnan(velocity_magnitude);

    % Clean up the mask
    moving_mask = clean_binary_mask(moving_mask);

    % Keep only the largest connected component
    moving_mask = largest_connected_component(moving_mask);

    %fprintf('Moving area covers %d pixels (%.1f%% of domain)\n', ...
    %    sum(moving_mask(:)), 100*sum(moving_mask(:))/numel(moving_mask));

    % Define interior points within the moving area, excluding boundaries
    interior_mask = moving_mask;

    % Create boundary buffer - exclude points too close to moving area boundary
    boundary_buffer = 2;
    for i = 1:boundary_buffer
        interior_mask = interior_mask & ~get_perimeter(interior_mask);
    end

    % Also exclude domain boundaries
    interior_mask(1:2,:) = false;
    interior_mask(end-1:end,:) = false;
    interior_mask(:,1:2) = false;
    interior_mask(:,end-1:end) = false;
    
    % %% Moving area detection using velocity values
    % % Option 1: Use separate thresholds for vx and vz components
    % vx_std = std(vx(:), 'omitnan');
    % vx_mean = mean(vx(:), 'omitnan');
    % 
    % % % Define thresholds for each component
    % % vx_threshold = vx_mean + 2 * vx_std; % Adjust multiplier as needed
    % % vz_threshold = vz_mean + 2 * vz_std; % Adjust multiplier as needed
    % 
    % % Define velocity thresholds (adjust these values as needed)
    % vx_threshold = 0.2; % Threshold for x-component velocity (m/s or your units)
    % vy_threshold = 0.2; % Threshold for y-component velocity (m/s or your units)
    % 
    % 
    % % Create moving area mask based on either component exceeding threshold
    % moving_mask = (vx > vx_threshold | vy > vy_threshold) & ...
    %               ~isnan(vx) & ~isnan(vy);
    % 
    % % Clean up the mask
    % moving_mask = clean_binary_mask(moving_mask);
    % 
    % % Keep only the largest connected component
    % moving_mask = largest_connected_component(moving_mask);
    % 
    % fprintf('Moving area covers %d pixels (%.1f%% of domain)\n', ...
    %     sum(moving_mask(:)), 100*sum(moving_mask(:))/numel(moving_mask));
    % 
    % % Define interior points within the moving area, excluding boundaries
    % interior_mask = moving_mask;
    % 
    % % Create boundary buffer - exclude points too close to moving area boundary
    % boundary_buffer = 4;
    % for i = 1:boundary_buffer
    %     interior_mask = interior_mask & ~get_perimeter(interior_mask);
    % end
    % 
    % % Also exclude domain boundaries
    % interior_mask(1:2,:) = false;
    % interior_mask(end-1:end,:) = false;
    % interior_mask(:,1:2) = false;
    % interior_mask(:,end-1:end) = false;

    % n_interior = sum(interior_mask(:));
    % fprintf('Number of interior calculation points: %d\n', n_interior);
    % 
    % if n_interior < 10
    %     error('Too few interior points for reliable inversion. Consider adjusting parameters.');
    % end
    % 
    % % Plot Calculation masks
    % figure()
    % mask_display = zeros(y_num, x_num);
    % mask_display(moving_mask) = 1;           % Moving area in blue
    % mask_display(interior_mask) = 2;         % Interior points in red
    % imagesc(x, flip(y), mask_display);
    % colormap(gca, [1 1 1; 0 0 1; 1 0 0]);   % White, Blue, Red
    % title('Calculation Domains');
    % xlabel('Easting (m)');
    % ylabel('Northing (m)');
    % axis equal tight;
    % 
    % area = n_interior*x_num*y_num;
    % 
    % fprintf('Area [square meters]: %d\n', area);
end

function nt  = calculate_nt(data_smallest, move)
    date_1 = data_smallest.Properties.VariableNames{move};
    date_2 = data_smallest.Properties.VariableNames{end};
    modifiedStr_1 = strrep(date_1, 'x', '');
    modifiedStr_2 = strrep(date_2, 'x', '');
    dateValue_1 = datetime(modifiedStr_1, 'InputFormat', 'yyyyMMdd');
    dateValue_2 = datetime(modifiedStr_2, 'InputFormat', 'yyyyMMdd');
    nt = days(dateValue_2 - dateValue_1);
end

function [dt, dateValue_2] = calculate_dt(data_smallest, n)
    date_1 = data_smallest.Properties.VariableNames{n-1};
    date_2 = data_smallest.Properties.VariableNames{n};
    % Remove the character 'x'
    modifiedStr_1 = strrep(date_1, 'x', '');
    modifiedStr_2 = strrep(date_2, 'x', '');
    % Convert the string to a datetime object
    dateValue_1 = datetime(modifiedStr_1, 'InputFormat', 'yyyyMMdd');
    %fprintf('Date')
    dateValue_2 = datetime(modifiedStr_2, 'InputFormat', 'yyyyMMdd');
    dt = days(dateValue_2 - dateValue_1); % dt (usually 12-15 days)
    %fprintf('Closest')
    %data{1}.Properties.VariableNames{idx_1+move};
    %data{2}.Properties.VariableNames{idx_2+move};
end