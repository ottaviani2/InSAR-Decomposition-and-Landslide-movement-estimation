function largest_mask = largest_connected_component(mask)
    % Find largest connected component
    [rows, cols] = size(mask);
    visited = false(rows, cols);
    largest_mask = false(rows, cols);
    max_size = 0;
    best_component = [];
    
    for i = 1:rows
        for j = 1:cols
            if mask(i,j) && ~visited(i,j)
                % Flood fill to find connected component
                [component, size_comp] = flood_fill(mask, visited, i, j);
                visited = visited | component;
                
                if size_comp > max_size
                    max_size = size_comp;
                    best_component = component;
                end
            end
        end
    end
    
    if ~isempty(best_component)
        largest_mask = best_component;
    end
end