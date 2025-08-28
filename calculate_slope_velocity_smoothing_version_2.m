function [DK_grid, DT_grid, DI_grid] = calculate_slope_velocity_smoothing_version_2(data, slope_azimuth_deg, slope_angle_deg, x_grid, y_grid, idx, max_distance)
% Inputs:
% data: Cell array of structures with LOS data
% slope_azimuth_deg: Slope azimuth angle (degrees)
% slope_angle_deg: Slope inclination angle (degrees)
% x_grid, y_grid: Grid coordinates
% epgs: EPSG code (for coordinate selection)

% Set default max_distance if not provided
if nargin < 7
    % Set default distance threshold to 50 meters
    max_distance = 50;
end

% Slope parameters (α = slope angle, β = slope azimuth)
alpha = deg2rad(slope_angle_deg); % Slope inclination angle (α)
beta = deg2rad(slope_azimuth_deg); % Slope azimuth angle (β)
s_z = size(data,2);

% Create meshgrid
[X, Y] = meshgrid(x_grid, y_grid);

% Read and interpolate all SAR data
for i = 1:s_z
    [inc,hdg,los, valid_mask] = read_sar(data{i}, X, Y, idx(i), max_distance);
    inc_t{i} = inc;
    hdg_t{i} = hdg;
    los_t{i} = los;
    valid_mask_t{i} = valid_mask;
end

% Create combined validity mask (all datasets must have valid data)
combined_valid_mask = valid_mask_t{1};
for i = 2:s_z
    combined_valid_mask = combined_valid_mask & valid_mask_t{i};
end

% INTERPOLATE THE VELOCITY GRIDS TO FILL GAPS
%fprintf('Interpolating velocity grids...\n');
for i = 1:s_z
    los_t{i} = interpolate_grid(los_t{i}, X, Y);
    %fprintf('Dataset %d: Interpolated %d NaN values\n', i, sum(isnan(los_t{i}(:))));
end

% Initialize output grids
[nrows, ncols] = size(X);
DK_grid = nan(nrows, ncols); % Slope-parallel motion
DT_grid = nan(nrows, ncols); % Vertical motion
DI_grid = nan(nrows, ncols); % Normal motion (perpendicular to slope)

% Loop over grid points
for i = 1:nrows
    for j = 1:ncols

        % Skip if no valid data at this point
        if ~combined_valid_mask(i,j)
            continue;
        end
        
        % Collect LOS velocities (now all should be interpolated)
        los_values = zeros(s_z, 1);
        valid_data = true;
        
        for n = 1:s_z
            los_values(n) = los_t{n}(i,j);
            if isnan(los_values(n))
                valid_data = false;
                break;
            end
        end
        
        % Only proceed if all data is valid
        if valid_data
            % Calculate projection coefficients for each dataset
            A = zeros(s_z, 3);
            R = los_values;
            
            for n = 1:s_z
                [a,b,c] = components(inc_t{n}, hdg_t{n}, alpha, beta, i, j);
                A(n,:) = [a, b, c];
            end
            
            % Check if we have valid geometry coefficients
            if ~any(isnan(A(:)))
                % Solve using least squares
                S = pinv(A) * R;
                DK_grid(i,j) = S(1); % Slope-parallel
                DT_grid(i,j) = S(2); % Vertical
                DI_grid(i,j) = S(3); % Normal to slope
            end
        end
    end
end

DK_grid = flip(flip(DK_grid,2),1);
DT_grid = flip(flip(DT_grid,2),1);
DI_grid = flip(flip(DI_grid,2),1);

% Only save points with valid data
valid_indices = ~isnan(DK_grid(:));
% T = [X(valid_indices) Y(valid_indices) DK_grid(valid_indices) DT_grid(valid_indices) DI_grid(valid_indices)];
% writematrix(T,'Scomposition.csv')
end

function smoothed_grid = interpolate_grid(grid, X, Y)
    % Smooth the grid using Gaussian filtering and interpolate NaN values
    
    % Count NaN values
    nan_mask = isnan(grid);
    nan_count = sum(nan_mask(:));
    
    %fprintf('  Processing grid: %d NaN values out of %d total points\n', nan_count, numel(grid));
    
    % Parameters for Gaussian smoothing
    sigma = 1.5;  % Standard deviation of Gaussian kernel (adjust for more/less smoothing)
    kernel_size = 2*ceil(6*sigma) + 1; % Kernel size (typically 6*sigma + 1)
    
    % Step 1: First fill NaN values if they exist
    if nan_count > 0
        grid_filled = fill_nan_values(grid, X, Y);
    else
        grid_filled = grid;
    end
    
    % Apply Gaussian smoothing
    smoothed_grid = gaussian_smooth(grid_filled, sigma, kernel_size);
    
    % Restore NaN values at locations where ALL surrounding values were NaN
    % (optional - comment out if you want to fill all NaN values)
    % smoothed_grid = restore_isolated_nans(smoothed_grid, nan_mask, grid);
    
    %fprintf('  Applied Gaussian smoothing with sigma=%.2f\n', sigma);
end

function filled_grid = fill_nan_values(grid, X, Y)
    % Fill NaN values before Gaussian smoothing
    
    [rows, cols] = size(grid);
    filled_grid = grid;
    
    % Find valid points
    valid_mask = ~isnan(grid);
    
    if sum(valid_mask(:)) < 3
        % Not enough valid points, fill with mean
        mean_val = mean(grid(:));
        filled_grid(isnan(filled_grid)) = mean_val;
        return;
    end
    
    % Use scatteredInterpolant for initial fill
    valid_x = X(valid_mask);
    valid_y = Y(valid_mask);
    valid_values = grid(valid_mask);
    
    F = scatteredInterpolant(valid_x, valid_y, valid_values, 'linear', 'nearest');
    
    % Fill NaN locations
    nan_mask = isnan(filled_grid);
    if sum(nan_mask(:)) > 0
        nan_x = X(nan_mask);
        nan_y = Y(nan_mask);
        filled_grid(nan_mask) = F(nan_x, nan_y);
    end
end

function smoothed = gaussian_smooth(grid, sigma, kernel_size)
    % Apply Gaussian smoothing to the grid
    
    % Create Gaussian kernel
    [x, y] = meshgrid(-(kernel_size-1)/2:(kernel_size-1)/2, -(kernel_size-1)/2:(kernel_size-1)/2);
    kernel = exp(-(x.^2 + y.^2) / (2*sigma^2));
    kernel = kernel / sum(kernel(:)); % Normalize
    
    % Apply convolution with proper boundary handling
    if exist('imfilter', 'file') == 2
        % Use imfilter if Image Processing Toolbox is available
        smoothed = imfilter(grid, kernel, 'replicate');
    else
        % Use conv2 with manual padding
        pad_size = floor(kernel_size/2);
        
        % Pad the grid by replicating edge values
        padded_grid = padarray(grid, [pad_size pad_size], 'replicate');
        
        % Apply convolution
        smoothed_padded = conv2(padded_grid, kernel, 'same');
        
        % Remove padding
        smoothed = smoothed_padded(pad_size+1:end-pad_size, pad_size+1:end-pad_size);
    end
end

function result = restore_isolated_nans(smoothed_grid, original_nan_mask, original_grid)
    % Restore NaN values where they were completely isolated (optional)
    
    result = smoothed_grid;
    [rows, cols] = size(original_grid);
    
    % For each original NaN location, check if it was completely surrounded by NaNs
    for i = 1:rows
        for j = 1:cols
            if original_nan_mask(i,j)
                % Check if this NaN was isolated (all neighbors were also NaN)
                neighbor_count = 0;
                valid_neighbor_count = 0;
                
                for di = -1:1
                    for dj = -1:1
                        if di == 0 && dj == 0
                            continue;
                        end
                        
                        ni = i + di;
                        nj = j + dj;
                        
                        if ni >= 1 && ni <= rows && nj >= 1 && nj <= cols
                            neighbor_count = neighbor_count + 1;
                            if ~isnan(original_grid(ni,nj))
                                valid_neighbor_count = valid_neighbor_count + 1;
                            end
                        end
                    end
                end
                
                % If this point had no valid neighbors, restore NaN
                if valid_neighbor_count == 0
                    result(i,j) = NaN;
                end
            end
        end
    end
end

function result = simple_interpolation(grid)
    % Simple interpolation using moving average
    % This gives you the behavior you described: 5 -> 0 becomes 5 -> 2.5 -> 0
    
    result = grid;
    [rows, cols] = size(grid);
    
    % Multiple passes to fill gaps
    for pass = 1:10 % Multiple passes for better filling
        changed = false;
        
        for i = 1:rows
            for j = 1:cols
                if isnan(result(i,j))
                    % Get neighborhood values
                    neighbors = [];
                    
                    % Check 8-connected neighbors
                    for di = -1:1
                        for dj = -1:1
                            if di == 0 && dj == 0
                                continue;
                            end
                            
                            ni = i + di;
                            nj = j + dj;
                            
                            if ni >= 1 && ni <= rows && nj >= 1 && nj <= cols
                                if ~isnan(result(ni,nj))
                                    neighbors = [neighbors, result(ni,nj)];
                                end
                            end
                        end
                    end
                    
                    % If we have neighbors, interpolate
                    if ~isempty(neighbors)
                        result(i,j) = mean(neighbors);
                        changed = true;
                    end
                end
            end
        end
        
        % If no changes in this pass, we're done
        if ~changed
            break;
        end
    end
end

function [inc,hdg,los,valid_mask] = read_sar(data, X, Y, idx,max_distance)
    data_x = data.easting;
    data_y = data.northing;

    % Remove NaN data points
    valid_data_mask = ~isnan(data.incidence_angle) & ~isnan(data.track_angle) & ~isnan(data.mean_velocity);
    data_x = data_x(valid_data_mask);
    data_y = data_y(valid_data_mask);
    data_inc = data.incidence_angle(valid_data_mask);
    data_hdg = data.track_angle(valid_data_mask);
    data_los = data.mean_velocity(valid_data_mask);
    % data_x = data_x;
    % data_y = data_y;
    % data_inc = data.incidence_angle;
    % data_hdg = data.track_angle;
    % data_los = data.mean_velocity;
    
    % Interpolate data onto the grid
    F_inc = scatteredInterpolant(data_x, data_y, data_inc, 'linear',  'nearest');
    F_hdg = scatteredInterpolant(data_x, data_y, data_hdg, 'linear',  'nearest');
    F_los = scatteredInterpolant(data_x, data_y, data{:,idx}, 'linear',  'nearest');
        
    % Interpolate values
    inc = deg2rad(F_inc(X, Y));
    hdg = deg2rad(F_hdg(X, Y));
    los = F_los(X, Y);

    % Create validity mask based on successful interpolation and distance
    valid_mask = ~isnan(inc) & ~isnan(hdg) & ~isnan(los);

    % Additional distance-based filtering
    % if max_distance > 0
    %     [nrows, ncols] = size(X);
    %     for i = 1:nrows
    %         for j = 1:ncols
    %             if valid_mask(i,j)
    %                 % Check distance to nearest data point
    %                 distances = sqrt((X(i,j) - data_x).^2 + (Y(i,j) - data_y).^2);
    %                 min_distance = min(distances);
    %                 if min_distance > max_distance
    %                     valid_mask(i,j) = false;
    %                     inc(i,j) = NaN;
    %                     hdg(i,j) = NaN;
    %                     los(i,j) = NaN;
    %                 end
    %             end
    %         end
    %     end
    % end
end
    
function [a,b,c] = components(inc,hdg,alpha,beta,i,j)
    % --- Compute projection coefficients (a, b, c) ---
    theta = inc(i,j); % Incidence angle (θ)
    phi = hdg(i,j); % Satellite heading (φ)
    
    a = cos(theta)*cos(alpha)*sin(beta) + sin(theta)*sin(phi)*cos(alpha)*cos(beta) + sin(theta)*cos(phi)*sin(alpha);
    b = -cos(theta)*sin(beta) + sin(theta)*sin(phi)*cos(beta);
    c = cos(theta)*sin(alpha)*sin(beta) + sin(theta)*sin(phi)*sin(alpha)*cos(beta) - sin(theta)*cos(phi)*cos(alpha);
end