function Grids = AdaptiveGridDivision_HCDS_SS(Archive, MinBoundary, MaxBoundary)
ArchiveObjs = normalize(Archive.objs, 1, 'range');
N = size(ArchiveObjs, 1);

%% 初始化第一个网格
Grids(1).LowerBound = MinBoundary;
Grids(1).UpperBound = MaxBoundary;
Grids(1).Indices = 1:N;
Grids(1).IsTerminal = false;

%% 划分网格
while true
    [flag, idx] = isOK(Grids, N);
    if flag == 1
        break;
    end
%     fprintf("numel(Grids): %d\n", numel(Grids));
%     fprintf("idx: %d\n", idx);
%     fprintf("Grids(idx).Indices: ");
%     disp(Grids(idx).Indices);
%     disp("-----------------------");
%     pause(0.5);
    
    indices = Grids(idx).Indices;
    objsInGrid = ArchiveObjs(indices, :);
    varVals = var(objsInGrid, 0, 1);
%     fprintf("varVals: %d\n", varVals);
    [~, maxDim] = max(varVals);
    splitVal = mean(objsInGrid(:, maxDim));
    leftIdx  = indices(objsInGrid(:, maxDim) <= splitVal);
    rightIdx = indices(objsInGrid(:, maxDim) > splitVal);
    
    if ~isempty(leftIdx) && ~isempty(rightIdx)
        leftGrid.LowerBound = Grids(idx).LowerBound;
        leftGrid.UpperBound = Grids(idx).UpperBound;
        leftGrid.UpperBound(maxDim) = splitVal;
        leftGrid.Indices = leftIdx;
        leftGrid.IsTerminal = false;
        Grids(idx) = leftGrid;
        
        rightGrid.LowerBound = Grids(idx).LowerBound;
        rightGrid.UpperBound = Grids(idx).UpperBound;
        rightGrid.LowerBound(maxDim) = splitVal;
        rightGrid.Indices = rightIdx;
        rightGrid.IsTerminal = false;
        Grids(end+1) = rightGrid; 
    end
    
    if isempty(leftIdx)
        rightGrid.LowerBound = Grids(idx).LowerBound;
        rightGrid.UpperBound = Grids(idx).UpperBound;
        rightGrid.LowerBound(maxDim) = splitVal;
        rightGrid.Indices = rightIdx;
        rightGrid.IsTerminal = false;
        Grids(idx) = rightGrid;
    end
    
    if isempty(rightIdx)
        leftGrid.LowerBound = Grids(idx).LowerBound;
        leftGrid.UpperBound = Grids(idx).UpperBound;
        leftGrid.UpperBound(maxDim) = splitVal;
        leftGrid.Indices = leftIdx;
        leftGrid.IsTerminal = false;
        Grids(idx) = leftGrid;
    end
    
end


end

function [flag, idx] = isOK(Grids, N)
flag = 1;
idx = 1;
for i = 1:numel(Grids)
   indices = Grids(i).Indices;
   if length(indices) > 0.05*N
%        fprintf("length(indices): %d\n", length(indices));
%        fprintf("i: %d\n", i);
       flag = 0;
       idx = i;
       break;
   end
end

end