function [DK_grid, DT_grid, DI_grid] = calculate_slope_velocity(data, slope_azimuth_deg, slope_angle_deg, x_grid, y_grid, epgs)
    % Inputs:
    %   asc_data, dsc_data: Structures with LOS data (ascending/descending)
    %   slope_azimuth_deg: Slope azimuth angle (degrees)
    %   slope_angle_deg: Slope inclination angle (degrees)
    %   x_grid, y_grid: Grid coordinates
    %   epgs: EPSG code (for coordinate selection)  

    % Slope parameters (α = slope angle, β = slope azimuth)
    alpha = deg2rad(slope_angle_deg); % Slope inclination angle (α)
    beta = deg2rad(slope_azimuth_deg); % Slope azimuth angle (β)
    s_z = size(data,2);
    % Create meshgrid
    [X, Y] = meshgrid(x_grid, y_grid);

    for i = 1:s_z
        [inc,hdg,los] = read_sar(data{i}, epgs, X, Y);
        inc_t{i} = inc;
        hdg_t{i} = hdg;
        los_t{i} = los;
    end
    % Initialize output grids
    [nrows, ncols] = size(X);
    DK_grid = nan(nrows, ncols); % Slope-parallel motion
    DT_grid = nan(nrows, ncols); % Vertical motion
    DI_grid = nan(nrows, ncols); % Normal motion (perpendicular to slope)

    % Loop over grid points
    for i = 1:nrows
        for j = 1:ncols
            % Skip if NaN
            k=1;
            % if isnan(los_t{k}(i,j)) || isnan(los_t{k+1}(i,j)) || isnan(los_t{k+2}(i,j))
            %     continue;
            % end
            % 
            for n = 1:s_z
                [a,b,c] = components(inc_t{n},hdg_t{n},alpha,beta,i,j); 
                a_t{n} = a; b_t{n} = b; c_t{n} = c;
            end
            % --- Set up the system of equations ---
            % DLOS = a*DK + b*DT + c*DI

            A = zeros(s_z,3);
            R = zeros(1,size(data,1));

            for n = 1:s_z
                A(n,:) = [a_t{n},b_t{n},c_t{n}];
                R(n) = los_t{n}(i,j);
            end

            % Solve using least squares (now stable without regularization)
            %S = A \ R';  % Equivalent to pinv(A)*b but the second is able
            %to manage matrix close to singular precision
            S = pinv(A) * R';

            DK_grid(i,j) = S(1);
            DT_grid(i,j) = S(2);
            DI_grid(i,j) = S(3);
        end
    end

    T = [X(:) Y(:) DK_grid(:) DT_grid(:) DI_grid(:)];
    writematrix(T,'Scomposition.csv')
end

function [inc,hdg,los] = read_sar(data, epgs, X, Y)
    % Interpolate data onto the grid
    if (epgs == 32632) || (epgs == 32633)
        F_inc = scatteredInterpolant(data.X, data.Y, data.incidence_angle, 'linear', 'nearest');
        F_hdg = scatteredInterpolant(data.X, data.Y, data.track_angle, 'linear', 'nearest');
        F_los = scatteredInterpolant(data.X, data.Y, data.mean_velocity, 'linear', 'nearest');
    else
        F_inc = scatteredInterpolant(data.easting, data.northing, data.incidence_angle, 'linear', 'nearest');
        F_hdg = scatteredInterpolant(data.easting, data.northing, data.track_angle, 'linear', 'nearest');
        F_los = scatteredInterpolant(data.easting, data.northing, data.mean_velocity, 'linear', 'nearest');
    end

    % Interpolate values
    inc = deg2rad(F_inc(X, Y));
    hdg = deg2rad(F_hdg(X, Y));
    los = F_los(X, Y);
end

function [a,b,c] = components(inc,hdg,alpha,beta,i,j) 
    % --- Compute projection coefficients (a, b, c) for ascending ---
    theta = inc(i,j); % Incidence angle (θ)
    phi = hdg(i,j);   % Satellite heading (φ)

    a = cos(theta)*cos(alpha)*sin(beta) + sin(theta)*sin(phi)*cos(alpha)*cos(beta) + sin(theta)*cos(phi)*sin(alpha);
    b = -cos(theta)*sin(beta) + sin(theta)*sin(phi)*cos(beta);
    c = cos(theta)*sin(alpha)*sin(beta) + sin(theta)*sin(phi)*sin(alpha)*cos(beta) - sin(theta)*cos(phi)*cos(alpha);
end
