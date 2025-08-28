function smoothed_grid = smooth_with_outlier_detection(grid, threshold)
    % threshold: number of MAD (median absolute deviation) units for outlier detection

    % Median filter (3x3 window)
    med_filtered = medfilt2(grid, [3 3], 'symmetric');

    % Compute deviation from local median
    deviation = abs(grid - med_filtered);

    % Estimate scale using MAD (robust)
    mad = medfilt2(abs(grid - med_filtered), [3 3], 'symmetric');

    % Avoid divide-by-zero
    mad(mad == 0) = eps;

    % Identify outliers
    is_outlier = deviation > threshold * mad;

    % Replace outliers with median, keep others
    smoothed_grid = grid;
    smoothed_grid(is_outlier) = med_filtered(is_outlier);
end