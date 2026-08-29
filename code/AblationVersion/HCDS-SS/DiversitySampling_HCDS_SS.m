function SamplingSolutions = DiversitySampling_HCDS_SS(Population, Archive,ArchiveMessage, Ndr,Ns,Problem)
%DIVERSITYSAMPLING_HCDSMOEA多样性采样

%% 参数设置
ArchiveDecs = Archive.decs;
ArchiveObjs = Archive.objs;
Gen = ArchiveMessage.Gen;
SelectTimes = ArchiveMessage.SelectTimes;
MaxObjectiveValues = max(ArchiveObjs, [], 1);
MinObjectiveValues = min(ArchiveObjs, [], 1);
Lower = Problem.lower;
Upper = Problem.upper;
N = size(ArchiveDecs, 1);

%% 自适应网格划分
MaxBoundary = MaxObjectiveValues + (MaxObjectiveValues - MinObjectiveValues)/2;
MinBoundary = MinObjectiveValues - (MaxObjectiveValues - MinObjectiveValues)/2;
Negative_Indices = MinBoundary < 0;
MinBoundary(Negative_Indices) = 0;
Grids = AdaptiveGridDivision_HCDS_SS(Archive, MinBoundary, MaxBoundary);

%% 选择稀疏程度最大的Ndr个网格
numGrids = numel(Grids);
disp(numGrids);
if numGrids < Ndr
    if rem(numGrids, 2) == 0
        Ndr = numGrids - 2;
    else
        Ndr = numGrids - 1;
    end
end

sparsity = zeros(numGrids, 1);
for i = 1:numGrids
    lowerB = Grids(i).LowerBound;
    upperB = Grids(i).UpperBound;
    numSol = numel(Grids(i).Indices);

    volume = prod(upperB - lowerB);

    sparsity(i) = volume / numSol;
end

[~, idx] = sort(sparsity, 'descend');
SparseGrids = Grids(idx(1:Ndr));



%% 从每个网格中，用基于树的采样策略，筛选出一个解
K = numel(SparseGrids);
SelectedIdx = nan(K,1);

for k = 1:K
    idxs = SparseGrids(k).Indices;   % 该网格内的解索引
    if isempty(idxs)
        % 若意外出现空网格（通常已被移除），跳过
        continue;
    end
    
    objs = [ SelectTimes(idxs(:)), -Gen(idxs(:)) ];
    isND = pareto_front(objs);
    rank1Idxs = idxs(isND);
    
    if isempty(rank1Idxs)
        % 兜底：若没有 rank1（极少），随机从 idxs 选一个
        chosen = idxs(randi(numel(idxs)));
    else
        % 从 rank1 中随机选一个
        chosen = rank1Idxs(randi(numel(rank1Idxs)));
    end

    SelectedIdx(k) = chosen;
    SelectTimes(chosen) = SelectTimes(chosen) + 1;
end

%% 更新外部档案
ArchiveMessage.SelectTimes = SelectTimes;

%% 方向
flag = zeros(1, Ndr);
available = find(flag == 0);        % 更新未选索引
pos = randi(length(available)); % 从剩余中随机选择
selectedPos = available(pos);  
flag(selectedPos) = 1;
parent1idx = SelectedIdx(selectedPos);


available = find(flag == 0);        % 更新未选索引
pos = randi(length(available)); % 从剩余中随机选择
selectedPos = available(pos);  
flag(selectedPos) = 1;
parent2idx = SelectedIdx(selectedPos);


SamplingSolutions = [];
dir = [];
dir = [(ArchiveDecs(parent1idx, :) - ArchiveDecs(parent2idx, :));dir];
[B1, B2] = GetLineBoxIntersections(ArchiveDecs(parent1idx, :), ArchiveDecs(parent2idx, :), Lower, Upper);

Steps = rand(Ns, 1);
count = sum(B2 > B1);
if count < length(B2)/2
    empty = B1;
    B1 = B2;
    B2 = empty;
end

for j = 1:Ns
    PopX = B1 + Steps(j)*(B2 - B1);
    PopX = max(min(repmat(Problem.upper,size(PopX,1),1),PopX),repmat(Problem.lower,size(PopX,1),1));
    SampleSolution = Problem.Evaluation(PopX);
    SamplingSolutions = [SamplingSolutions,SampleSolution];
end


for i = 2:Ndr/2
    
    available = find(flag == 0);        % 更新未选索引
    pos = randi(length(available)); % 从剩余中随机选择
    selectedPos = available(pos);  
    flag(selectedPos) = 1;
    parent1idx = SelectedIdx(selectedPos);

        
    maxtheta = -2;
    parent2idx = -1;
    available = find(flag == 0);
    idx2 = -2;
    for j = 1:length(available)
        idx2 = available(j);
        dir2 = ArchiveDecs(parent1idx,:) - ArchiveDecs(SelectedIdx(idx2),:);
        theta = calAvgAngel(dir, dir2);
        if theta > maxtheta
            maxtheta = theta;
            parent2idx = SelectedIdx(idx2);
            bestIdxPos = idx2;
        end
    end
    flag(bestIdxPos) = 1;
    dir = [dir;ArchiveDecs(parent1idx,:) - ArchiveDecs(parent2idx,:)];
    
    [B1, B2] = GetLineBoxIntersections(ArchiveDecs(parent1idx, :), ArchiveDecs(parent2idx, :), Lower, Upper);
    Steps = rand(Ns, 1);
    for j = 1:Ns
        PopX = B1 + Steps(j)*(B2 - B1);
        PopX = max(min(repmat(Problem.upper,size(PopX,1),1),PopX),repmat(Problem.lower,size(PopX,1),1));
        SampleSolution = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions,SampleSolution];
    end
end

end

%% 非支配排序
function isND = pareto_front(Objs)
% Objs: p x m 矩阵，均为最小化目标（返回逻辑向量，true 表示非支配）
p = size(Objs,1);
isND = true(p,1);
for i = 1:p
    if ~isND(i), continue; end
    for j = 1:p
        if i == j, continue; end
        % 若 j 支配 i（j 在所有目标上不差且在某一目标严格更好）
        if all(Objs(j,:) <= Objs(i,:)) && any(Objs(j,:) < Objs(i,:))
            isND(i) = false;
            break;
        end
    end
end
end

function [B1, B2] = GetLineBoxIntersections(P1, P2, Lower, Upper)
% 获取 P1->P2 连线的延长线与超矩形边界的两个交点
% B1: λ<=0 方向交点
% B2: λ>=1 方向交点
% 输入均为 1×D 向量

dir = P2 - P1;        % 方向向量
D = length(P1);

% 初始化 λ 区间
lambdaMin = -inf;     % 用于计算 B1 (λ ≤ 0)
lambdaMax = inf;      % 用于计算 B2 (λ ≥ 1)

for d = 1:D
    if dir(d) ~= 0
        lambda1 = (Lower(d) - P1(d)) / dir(d);
        lambda2 = (Upper(d) - P1(d)) / dir(d);

        % 对两种情况排序，使 lambdaLow <= lambdaHigh
        lamLow  = min(lambda1, lambda2);
        lamHigh = max(lambda1, lambda2);

        % 区间收缩
        lambdaMin = max(lambdaMin, lamLow);
        lambdaMax = min(lambdaMax, lamHigh);
    end
end

% 计算交点
B1 = P1 + lambdaMin * dir;   % 对应 λ ≤ 0 方向的交点
B2 = P1 + lambdaMax * dir;   % 对应 λ ≥ 1 方向的交点
end

function avgAngel = calAvgAngel(dir, dir2)
Ndir = size(dir, 1);
avgAngel = 0;
for i = 1:Ndir
   dir1 = dir(i, :);
   avgAngel = avgAngel + acos(dot(dir1,dir2)/(norm(dir1)*norm(dir2)));
end
avgAngel = avgAngel/Ndir;
end