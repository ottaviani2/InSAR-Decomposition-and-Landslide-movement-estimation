function perim_mask = get_perimeter(mask)
    % Get perimeter of binary mask
    [rows, cols] = size(mask);
    perim_mask = false(rows, cols);
    
    for i = 2:rows-1
        for j = 2:cols-1
            if mask(i,j)
                % Check if any 4-connected neighbor is false
                neighbors = [mask(i-1,j), mask(i+1,j), mask(i,j-1), mask(i,j+1)];
                if ~all(neighbors)
                    perim_mask(i,j) = true;
                end
            end
        end
    end
    
    % Handle borders
    perim_mask(1,:) = perim_mask(1,:) | mask(1,:);
    perim_mask(end,:) = perim_mask(end,:) | mask(end,:);
    perim_mask(:,1) = perim_mask(:,1) | mask(:,1);
    perim_mask(:,end) = perim_mask(:,end) | mask(:,end);
end