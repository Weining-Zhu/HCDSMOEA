function SamplingSolutions = DiversitySampling_HCDS_IL(Population, Archive, ArchiveMessage, Ndr, Ns, Problem)
%DIVERSITYSAMPLING_HCDSMOEA 多样性采样
% 整体替换为“解对连线采样”
% 不再使用自适应网格和稀疏性选择
% 当目标空间完全退化（Archive.objs 全相同）时，回退到 DEOperator

%% 参数设置
ArchiveDecs = Archive.decs;
ArchiveObjs = Archive.objs;
Gen = ArchiveMessage.Gen;
SelectTimes = ArchiveMessage.SelectTimes;

%% =========================
%  退化判定：如果目标值全相同，直接用 DE
% =========================
numUniqueObjs = size(unique(ArchiveObjs, 'rows'), 1);
if numUniqueObjs <= 1
    SamplingSolutions = DEOperator_HCDS_IL(Population, Archive, Problem);
    return;
end

numArchive = size(ArchiveDecs, 1);

% 档案解数量不足 2，无法构造解对
if numArchive < 2
    SamplingSolutions = DEOperator_HCDS_IL(Population, Archive, Problem);
    return;
end

%% =========================
%  代表解选择
%  直接从 Archive 中选 Ndr 个代表解
%  优先选择 SelectTimes 小、Gen 大的解
% =========================
if numArchive < Ndr
    if rem(numArchive, 2) == 0
        Ndr = numArchive;
    else
        Ndr = numArchive - 1;
    end
end

if Ndr < 2
    SamplingSolutions = DEOperator_HCDS_IL(Population, Archive, Problem);
    return;
end

score = [SelectTimes(:), -Gen(:)];
isND = pareto_front(score);
candidateIdx = find(isND);

if numel(candidateIdx) >= Ndr
    perm = randperm(numel(candidateIdx), Ndr);
    SelectedIdx = candidateIdx(perm);
else
    % 若非支配候选不足，则先保留全部，再从剩余中补足
    remainingIdx = setdiff((1:numArchive)', candidateIdx);
    needNum = Ndr - numel(candidateIdx);

    if numel(remainingIdx) < needNum
        needNum = numel(remainingIdx);
    end

    if needNum > 0
        objsRemain = [SelectTimes(remainingIdx(:)), -Gen(remainingIdx(:))];
        [~, order] = sortrows(objsRemain, [1 2]);  % 先按 SelectTimes 升序，再按 -Gen 升序
        supplementIdx = remainingIdx(order(1:needNum));
        SelectedIdx = [candidateIdx; supplementIdx];
    else
        SelectedIdx = candidateIdx;
    end
end

SelectedIdx = SelectedIdx(:);

% 若最终数量为奇数，去掉最后一个，保证可两两配对
if mod(length(SelectedIdx), 2) ~= 0
    SelectedIdx(end) = [];
end

Ndr = length(SelectedIdx);

if Ndr < 2
    SamplingSolutions = DEOperator_HCDS_IL(Population, Archive, Problem);
    return;
end

% 更新选择次数
SelectTimes(SelectedIdx) = SelectTimes(SelectedIdx) + 1;
ArchiveMessage.SelectTimes = SelectTimes;

%% =========================
%  解对连线采样
% =========================
valid = false;
maxTry = 20;
tryCount = 0;

while ~valid && tryCount < maxTry
    tryCount = tryCount + 1;

    shuffledIndex = SelectedIdx(randperm(length(SelectedIdx)));
    pairings = reshape(shuffledIndex, 2, []);

    startPoints = ArchiveDecs(pairings(1, :), :);
    endPoints   = ArchiveDecs(pairings(2, :), :);
    Directions  = endPoints - startPoints;

    % 只要不存在完全重合的解对，就认为配对有效
    valid = ~any(all(Directions == 0, 2));
end

if ~valid
    SamplingSolutions = DEOperator_HCDS_IL(Population, Archive, Problem);
    return;
end

SamplingSolutions = [];

for j = 1:size(pairings, 2)
    startPoint = ArchiveDecs(pairings(1, j), :);
    endPoint   = ArchiveDecs(pairings(2, j), :);

    if all(startPoint == endPoint)
        continue;
    end

    SampleSolutiontemp = GenerateSampleSolution2(Problem, startPoint, endPoint, Ns);
    SamplingSolutions = [SamplingSolutions, SampleSolutiontemp];
end

% 如果没有生成新解，则回退到 DE
if isempty(SamplingSolutions)
    SamplingSolutions = DEOperator_HCDS_IL(Population, Archive, Problem);
end

end

%% 非支配筛选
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

%% 解对连线采样
function SampleSolution = GenerateSampleSolution2(Problem, startPoint, endPoint, cN)
SampleSolution = [];
Upper = Problem.upper; 
Lower = Problem.lower;

Direction = endPoint - startPoint;

% 若方向为零，直接返回空
if all(Direction == 0)
    return;
end

t_min = zeros(1, length(startPoint));
t_max = zeros(1, length(startPoint));

for i = 1:length(Direction)
    if Direction(i) ~= 0
        t_min(i) = (Lower(i) - startPoint(i)) / Direction(i);
        t_max(i) = (Upper(i) - startPoint(i)) / Direction(i);

        if t_min(i) > t_max(i)
            temp = t_min(i);
            t_min(i) = t_max(i);
            t_max(i) = temp;
        end
    end
end

valid_t_min = t_min(Direction ~= 0);
valid_t_max = t_max(Direction ~= 0);

if isempty(valid_t_min) || isempty(valid_t_max)
    return;
end

t_final_min = max(valid_t_min);
t_final_max = min(valid_t_max);

% 无可行交段
if t_final_min > t_final_max
    return;
end

intersectionPoint1 = startPoint + t_final_min .* Direction;
intersectionPoint2 = startPoint + t_final_max .* Direction;

lambda = rand(cN, 1);
PopX = repmat(intersectionPoint1, cN, 1) + ...
       repmat(lambda, 1, Problem.D) .* repmat((intersectionPoint2 - intersectionPoint1), cN, 1);

PopX = max(min(repmat(Problem.upper, size(PopX,1), 1), PopX), ...
           repmat(Problem.lower, size(PopX,1), 1));

SampleSolution = Problem.Evaluation(PopX);
end