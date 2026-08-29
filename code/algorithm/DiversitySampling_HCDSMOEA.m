function SamplingSolutions = DiversitySampling_HCDSMOEA(Population, Archive, ArchiveMessage, Ndr, Ns,theta,Problem)
%DIVERSITYSAMPLING_HCDSMOEA 多样性采样
% 当目标空间完全退化（Archive.objs 全相同）时，回退到 DEOperator

%% 参数设置
ArchiveDecs = Archive.decs;
ArchiveObjs = Archive.objs;
Gen = ArchiveMessage.Gen;
SelectTimes = ArchiveMessage.SelectTimes;
Lower = Problem.lower;
Upper = Problem.upper;

%% =========================
%  退化判定：如果目标值全相同，直接用 DE
% =========================
numUniqueObjs = size(unique(ArchiveObjs, 'rows'), 1);
if numUniqueObjs <= 1
    SamplingSolutions = DEOperator_HCDSMOEA(Population, Archive, Problem);
    return;
end

%% 自适应网格划分
MaxObjectiveValues = max(ArchiveObjs, [], 1);
MinObjectiveValues = min(ArchiveObjs, [], 1);

MaxBoundary = MaxObjectiveValues + (MaxObjectiveValues - MinObjectiveValues) / 2;
MinBoundary = MinObjectiveValues - (MaxObjectiveValues - MinObjectiveValues) / 2;
Negative_Indices = MinBoundary < 0;
MinBoundary(Negative_Indices) = 0;

Grids = AdaptiveGridDivision(Archive, MinBoundary, MaxBoundary, theta);

%% 选择稀疏程度最大的 Ndr 个网格
numGrids = numel(Grids);

% 网格数不足 2，无法构造方向，直接回退到 DE
if numGrids < 2
    SamplingSolutions = DEOperator_HCDSMOEA(Population, Archive, Problem);
    return;
end

if numGrids < Ndr
    if rem(numGrids, 2) == 0
        Ndr = numGrids;
    else
        Ndr = numGrids - 1;
    end
end

if Ndr < 2
    SamplingSolutions = DEOperator_HCDSMOEA(Population, Archive, Problem);
    return;
end

sparsity = zeros(numGrids, 1);
for i = 1:numGrids
    lowerB = Grids(i).LowerBound;
    upperB = Grids(i).UpperBound;
    numSol = numel(Grids(i).Indices);

    if numSol == 0
        sparsity(i) = -inf;
        continue;
    end

    volume = prod(upperB - lowerB);
    sparsity(i) = volume / numSol;
end

[~, idx] = sort(sparsity, 'descend');
SparseGrids = Grids(idx(1:Ndr));

%% 从每个网格中，用基于树的采样策略，筛选出一个解
K = numel(SparseGrids);
SelectedIdx = nan(K, 1);

for k = 1:K
    idxs = SparseGrids(k).Indices;
    if isempty(idxs)
        continue;
    end

    objs = [SelectTimes(idxs(:)), -Gen(idxs(:))];
    isND = pareto_front(objs);
    rank1Idxs = idxs(isND);

    if isempty(rank1Idxs)
        chosen = idxs(randi(numel(idxs)));
    else
        chosen = rank1Idxs(randi(numel(rank1Idxs)));
    end

    SelectedIdx(k) = chosen;
    SelectTimes(chosen) = SelectTimes(chosen) + 1;
end

%% 更新外部档案
ArchiveMessage.SelectTimes = SelectTimes;

%% 去掉无效索引
SelectedIdx = SelectedIdx(~isnan(SelectedIdx));
Ndr = numel(SelectedIdx);

if Ndr < 2
    SamplingSolutions = DEOperator_HCDSMOEA(Population, Archive, Problem);
    return;
end

%% 方向采样
flag = zeros(1, Ndr);

available = find(flag == 0);
if numel(available) < 2
    SamplingSolutions = DEOperator_HCDSMOEA(Population, Archive, Problem);
    return;
end

% 随机选第一个父代
pos = randi(numel(available));
selectedPos = available(pos);
flag(selectedPos) = 1;
parent1idx = SelectedIdx(selectedPos);

% 随机选第二个父代
available = find(flag == 0);
if isempty(available)
    SamplingSolutions = DEOperator_HCDSMOEA(Population, Archive, Problem);
    return;
end

pos = randi(numel(available));
selectedPos = available(pos);
flag(selectedPos) = 1;
parent2idx = SelectedIdx(selectedPos);

SamplingSolutions = [];
dir = [];

dir = [ArchiveDecs(parent1idx, :) - ArchiveDecs(parent2idx, :); dir];
[B1, B2] = GetLineBoxIntersections(ArchiveDecs(parent1idx, :), ArchiveDecs(parent2idx, :), Lower, Upper);

Steps = rand(Ns, 1);
count = sum(B2 > B1);
if count < length(B2) / 2
    temp = B1;
    B1 = B2;
    B2 = temp;
end

for j = 1:Ns
    PopX = B1 + Steps(j) * (B2 - B1);
    PopX = max(min(repmat(Problem.upper, size(PopX,1), 1), PopX), repmat(Problem.lower, size(PopX,1), 1));
    SampleSolution = Problem.Evaluation(PopX);
    SamplingSolutions = [SamplingSolutions, SampleSolution];
end

for i = 2:floor(Ndr / 2)

    available = find(flag == 0);
    if isempty(available)
        break;
    end

    pos = randi(numel(available));
    selectedPos = available(pos);
    flag(selectedPos) = 1;
    parent1idx = SelectedIdx(selectedPos);

    maxtheta = -inf;
    parent2idx = -1;
    bestIdxPos = [];

    available = find(flag == 0);
    if isempty(available)
        break;
    end

    for j = 1:length(available)
        idx2 = available(j);
        candIdx = SelectedIdx(idx2);

        dir2 = ArchiveDecs(parent1idx, :) - ArchiveDecs(candIdx, :);
        theta = calAvgAngel(dir, dir2);

        if theta > maxtheta
            maxtheta = theta;
            parent2idx = candIdx;
            bestIdxPos = idx2;
        end
    end

    if isempty(bestIdxPos) || parent2idx == -1
        break;
    end

    flag(bestIdxPos) = 1;
    dir = [dir; ArchiveDecs(parent1idx, :) - ArchiveDecs(parent2idx, :)];

    [B1, B2] = GetLineBoxIntersections(ArchiveDecs(parent1idx, :), ArchiveDecs(parent2idx, :), Lower, Upper);
    Steps = rand(Ns, 1);

    for j = 1:Ns
        PopX = B1 + Steps(j) * (B2 - B1);
        PopX = max(min(repmat(Problem.upper, size(PopX,1), 1), PopX), repmat(Problem.lower, size(PopX,1), 1));
        SampleSolution = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions, SampleSolution];
    end
end

% 如果方向采样意外没产生解，回退到 DE
if isempty(SamplingSolutions)
    SamplingSolutions = DEOperator_HCDSMOEA(Population, Archive, Problem);
end

end

%% 非支配排序
function isND = pareto_front(Objs)
p = size(Objs, 1);
isND = true(p, 1);
for i = 1:p
    if ~isND(i), continue; end
    for j = 1:p
        if i == j, continue; end
        if all(Objs(j, :) <= Objs(i, :)) && any(Objs(j, :) < Objs(i, :))
            isND(i) = false;
            break;
        end
    end
end
end

function [B1, B2] = GetLineBoxIntersections(P1, P2, Lower, Upper)
dir = P2 - P1;
D = length(P1);

% 零向量保护
if all(dir == 0)
    B1 = P1;
    B2 = P2;
    return;
end

lambdaMin = -inf;
lambdaMax = inf;

for d = 1:D
    if dir(d) ~= 0
        lambda1 = (Lower(d) - P1(d)) / dir(d);
        lambda2 = (Upper(d) - P1(d)) / dir(d);

        lamLow  = min(lambda1, lambda2);
        lamHigh = max(lambda1, lambda2);

        lambdaMin = max(lambdaMin, lamLow);
        lambdaMax = min(lambdaMax, lamHigh);
    end
end

B1 = P1 + lambdaMin * dir;
B2 = P1 + lambdaMax * dir;
end

function avgAngel = calAvgAngel(dir, dir2)
Ndir = size(dir, 1);

if isempty(dir) || norm(dir2) == 0
    avgAngel = -inf;
    return;
end

sumAngel = 0;
validCnt = 0;

for i = 1:Ndir
    dir1 = dir(i, :);
    n1 = norm(dir1);
    n2 = norm(dir2);

    if n1 == 0 || n2 == 0
        continue;
    end

    cosv = dot(dir1, dir2) / (n1 * n2);
    cosv = max(-1, min(1, cosv));  % 数值稳定
    sumAngel = sumAngel + acos(cosv);
    validCnt = validCnt + 1;
end

if validCnt == 0
    avgAngel = -inf;
else
    avgAngel = sumAngel / validCnt;
end
end