function [component, comp_size] = flood_fill(mask, visited, start_i, start_j)
    % Simple flood fill algorithm
    [rows, cols] = size(mask);
    component = false(rows, cols);
    stack = [start_i, start_j];
    comp_size = 0;
    
    while ~isempty(stack)
        i = stack(end, 1);
        j = stack(end, 2);
        stack(end, :) = [];
        
        if i < 1 || i > rows || j < 1 || j > cols || ...
           visited(i,j) || ~mask(i,j) || component(i,j)
            continue;
        end
        
        component(i,j) = true;
        comp_size = comp_size + 1;
        
        % Add 4-connected neighbors to stack
        stack = [stack; i-1, j; i+1, j; i, j-1; i, j+1];
    end
end
