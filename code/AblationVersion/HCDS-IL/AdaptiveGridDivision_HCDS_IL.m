function Grids = AdaptiveGridDivision_HCDS_IL(Archive, MinBoundary, MaxBoundary)
% AdaptiveGridDivision
% 说明：
% 1) 用归一化后的目标值计算方差，并确定优先划分维度
% 2) 用归一化后的值判断左右子区域
% 3) 用真实目标值更新网格边界
% 4) 若当前维无法有效划分，则尝试下一大方差维
% 5) 若所有维都无法有效划分，则将该网格标记为终止，避免死循环

    ArchiveObjsReal = Archive.objs;                         % 真实目标值
    ArchiveObjsNorm = normalize(ArchiveObjsReal, 1, 'range'); % 按列归一化
    N = size(ArchiveObjsReal, 1);
    M = size(ArchiveObjsReal, 2);

    %% 初始化第一个网格
    Grids = struct();
    Grids(1).LowerBound = MinBoundary;
    Grids(1).UpperBound = MaxBoundary;
    Grids(1).Indices    = 1:N;
    Grids(1).IsTerminal = false;

    %% 防御性保护，避免异常情况下无限循环
    maxIter = 100000;
    iter = 0;

    %% 划分网格
    while true
        iter = iter + 1;
        if iter > maxIter
            warning('AdaptiveGridDivision: reached maximum iteration limit, force stop.');
            break;
        end

        [flag, idx] = isOK(Grids, N);
      
        if flag == 1
            break;
        end

        indices = Grids(idx).Indices;
        if isempty(indices)
            Grids(idx).IsTerminal = true;
            continue;
        end

        % 当前网格对应的真实/归一化目标值
        objsReal = ArchiveObjsReal(indices, :);
        objsNorm = ArchiveObjsNorm(indices, :);

        % 保存父网格边界，避免左右子网格边界继承出错
        parentLower = Grids(idx).LowerBound;
        parentUpper = Grids(idx).UpperBound;

        % 按方差从大到小排序，逐维尝试
        varVals = var(objsNorm, 0, 1);
        [~, dimOrder] = sort(varVals, 'descend');

        splitSuccess = false;

        for t = 1:M
            
            dim = dimOrder(t);

            valsNorm = objsNorm(:, dim);
            valsReal = objsReal(:, dim);

            % 该维若全相同，则无法划分，尝试下一维
            if all(valsNorm == valsNorm(1))
                fprintf('  dim %d skipped: all values identical\n', dim);
                continue;
            end

            % 用归一化值均值做划分
            splitValNorm = mean(valsNorm);

            leftMask  = valsNorm <= splitValNorm;
            rightMask = valsNorm >  splitValNorm;

            leftIdx  = indices(leftMask);
            rightIdx = indices(rightMask);
            
           
            
            % 把归一化切分点映射到真实空间
            % 注意：normalize(..., 'range') 是全局按列归一化，因此这里也用全局 min/max 映射
            realMin = min(ArchiveObjsReal(:, dim));
            realMax = max(ArchiveObjsReal(:, dim));

            if realMax > realMin
                splitValReal = realMin + splitValNorm * (realMax - realMin);
            else
                splitValReal = realMin;
            end

            % =========================
            % 情况1：两边都非空 -> 正常划分
            % =========================
            if ~isempty(leftIdx) && ~isempty(rightIdx)
                leftGrid.LowerBound = parentLower;
                leftGrid.UpperBound = parentUpper;
                leftGrid.UpperBound(dim) = splitValReal;
                leftGrid.Indices = leftIdx;
                leftGrid.IsTerminal = false;

                rightGrid.LowerBound = parentLower;
                rightGrid.UpperBound = parentUpper;
                rightGrid.LowerBound(dim) = splitValReal;
                rightGrid.Indices = rightIdx;
                rightGrid.IsTerminal = false;

                Grids(idx) = leftGrid;
                Grids(end+1) = rightGrid;

                splitSuccess = true;
                break;
            end

            % =========================
            % 情况2：左边空 -> 丢掉左边，保留右边
            % 但若右边仍是全部点，说明没有有效划分，继续试下一维
            % =========================
            if isempty(leftIdx) && ~isempty(rightIdx)
                if length(rightIdx) < length(indices)
                    newGrid.LowerBound = parentLower;
                    newGrid.UpperBound = parentUpper;
                    newGrid.LowerBound(dim) = splitValReal;
                    newGrid.Indices = rightIdx;
                    newGrid.IsTerminal = false;

                    Grids(idx) = newGrid;
                    splitSuccess = true;
                    break;
                else
                    continue;
                end
            end

            % =========================
            % 情况3：右边空 -> 丢掉右边，保留左边
            % 但若左边仍是全部点，说明没有有效划分，继续试下一维
            % =========================
            if isempty(rightIdx) && ~isempty(leftIdx)
                if length(leftIdx) < length(indices)
                    newGrid.LowerBound = parentLower;
                    newGrid.UpperBound = parentUpper;
                    newGrid.UpperBound(dim) = splitValReal;
                    newGrid.Indices = leftIdx;
                    newGrid.IsTerminal = false;

                    Grids(idx) = newGrid;
                    splitSuccess = true;
                    break;
                else
                    continue;
                end
            end
            
        end

        % 所有维都尝试后仍无法有效划分，则终止该网格
        if ~splitSuccess
                
            Grids(idx).IsTerminal = true;
        end
    end
end


function [flag, idx] = isOK(Grids, N)
% 判断是否还存在需要继续划分的网格
% 当前逻辑：只要存在一个非终止网格，其点数 > 0.05*N，就继续划分

    flag = 1;
    idx = 1;

    for i = 1:numel(Grids)
        indices = Grids(i).Indices;
        if ~Grids(i).IsTerminal && length(indices) > 0.05 * N
            flag = 0;
            idx = i;
            break;
        end
    end
end