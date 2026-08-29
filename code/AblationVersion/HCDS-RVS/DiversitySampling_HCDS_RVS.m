function [SamplingSolutions, idC] = DiversitySampling_HCDS_RVS(Population, Archive, ArchiveMessage, Ndr, Ns, Problem, V, idC, thetaC)
%DIVERSITYSAMPLING_HCDSMOEA 多样性采样
% 仅将“稀疏划分+选解”替换为“基于参考向量和计数器的选择方法”
% 后续解对连线采样部分保持不变
% 当目标空间完全退化（Archive.objs 全相同）时，回退到 DEOperator

%% 参数设置
ArchiveDecs = Archive.decs;
ArchiveObjs = Archive.objs;
Lower = Problem.lower;
Upper = Problem.upper;

%% =========================
%  退化判定：如果目标值全相同，直接用 DE
% =========================
numUniqueObjs = size(unique(ArchiveObjs, 'rows'), 1);
if numUniqueObjs <= 1
    SamplingSolutions = DEOperator_HCDS_RVS(Population, Archive, Problem);
    return;
end

%% =========================
%  基于参考向量 + 计数器的代表解选择
% =========================
numV = size(V, 1);

if numV < 2
    SamplingSolutions = DEOperator_HCDS_RVS(Population, Archive, Problem);
    return;
end

if numV < Ndr
    if rem(numV, 2) == 0
        Ndr = numV;
    else
        Ndr = numV - 1;
    end
end

if Ndr < 2
    SamplingSolutions = DEOperator_HCDS_RVS(Population, Archive, Problem);
    return;
end

SC = zeros(Ndr, 1);
if (max(idC) - min(idC)) > thetaC
    [~, sorted_index] = sort(idC);
    SC = sorted_index(1:Ndr);
else
    SC = randperm(numV, Ndr);
end

idC(SC) = idC(SC) + 1;
SV = V(SC, :);

% 从 Archive 中为这些参考向量选择代表解
guidIIndex = getRepresetativeSolution_HCDS_RVS(Archive, SV);

% 去除无效索引
guidIIndex = guidIIndex(guidIIndex > 0);

% 去重，避免多个参考向量映射到同一个解
guidIIndex = unique(guidIIndex, 'stable');

if mod(length(guidIIndex), 2) ~= 0
    guidIIndex(end) = [];
end

Ndr = length(guidIIndex);

if Ndr < 2
    SamplingSolutions = DEOperator_HCDS_RVS(Population, Archive, Problem);
    return;
end

SelectedIdx = guidIIndex;

%% =========================
%  后续解对连线采样：保持原逻辑
% =========================
flag = zeros(1, Ndr);

available = find(flag == 0);
if numel(available) < 2
    SamplingSolutions = DEOperator_HCDS_RVS(Population, Archive, Problem);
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
    SamplingSolutions = DEOperator_HCDS_RVS(Population, Archive, Problem);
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

if isempty(SamplingSolutions)
    SamplingSolutions = DEOperator_HCDS_RVS(Population, Archive, Problem);
end

end

%% 基于参考向量选择代表解
function guidIIndex = getRepresetativeSolution_HCDS_RVS(P, V)
Obj = P.objs;
guidIIndex = zeros(size(V, 1), 1);
AssignIndex = zeros(size(Obj, 1), 1);
AssignAngle = zeros(size(Obj, 1), 1);
flag = zeros(size(Obj, 1), 1);
np = size(Obj,1);

Objs = (Obj - repmat(min(Obj), np, 1)) ./ ...
       (repmat(max(Obj), np, 1) - repmat(min(Obj), np, 1) + 1e-5);

for i = 1:size(Objs, 1)
    Dot = sum((repmat(Objs(i,:), size(V, 1), 1) .* V), 2);
    Norm = repmat(norm(Objs(i, :)), size(V, 1), 1) .* vecnorm(V, 2, 2);
    cos_theta = Dot ./ Norm;
    [max_cos, max_index] = max(cos_theta);
    AssignIndex(i) = max_index;
    AssignAngle(i) = max_cos;
end

for i = 1:size(V, 1)
    idx = find(AssignIndex == i);
    if ~isempty(idx)
        angle = AssignAngle(idx);
        [~, max_index] = max(angle);
        guidIIndex(i) = idx(max_index);
        flag(guidIIndex(i)) = 1;
    end
end

for i = 1:size(V, 1)
    idx = find(AssignIndex == i);
    if isempty(idx)
        max_cos = -1;
        max_index = -1;
        for j = 1:size(Objs, 1)
            if flag(j) == 0
                Dot = sum(V(i, :) .* Objs(j, :));
                Norm = norm(V(i, :)) * norm(Objs(j, :));
                if Norm == 0
                    continue;
                end
                cos_theta = Dot / Norm;
                if cos_theta > max_cos
                    max_cos = cos_theta;
                    max_index = j;
                end
            end
        end
        if max_index ~= -1
            guidIIndex(i) = max_index;
            flag(max_index) = 1;
        end
    end
end
end

function [B1, B2] = GetLineBoxIntersections(P1, P2, Lower, Upper)
dir = P2 - P1;
D = length(P1);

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
    cosv = max(-1, min(1, cosv));
    sumAngel = sumAngel + acos(cosv);
    validCnt = validCnt + 1;
end

if validCnt == 0
    avgAngel = -inf;
else
    avgAngel = sumAngel / validCnt;
end
end