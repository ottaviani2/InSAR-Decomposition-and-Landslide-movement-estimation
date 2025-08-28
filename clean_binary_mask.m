function cleaned_mask = clean_binary_mask(mask)
    % Simple morphological operations without Image Processing Toolbox
    [rows, cols] = size(mask);
    
    % Remove isolated pixels (opening operation)
    temp_mask = false(rows, cols);
    for i = 2:rows-1
        for j = 2:cols-1
            if mask(i,j)
                % Check if pixel has at least 2 neighbors
                neighbors = mask(i-1:i+1, j-1:j+1);
                if sum(neighbors(:)) >= 3 % Including center pixel
                    temp_mask(i,j) = true;
                end
            end
        end
    end
    
    % Fill small gaps (closing operation)
    cleaned_mask = temp_mask;
    for i = 2:rows-1
        for j = 2:cols-1
            if ~cleaned_mask(i,j)
                % Check if surrounded by enough true pixels
                neighbors = temp_mask(i-1:i+1, j-1:j+1);
                if sum(neighbors(:)) >= 6
                    cleaned_mask(i,j) = true;
                end
            end
        end
    end
end