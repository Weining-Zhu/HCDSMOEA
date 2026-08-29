function SamplingSolutions = ConverceSampling_HCDS_PS(OldPopulation,Population,Ncr,Ns,ArchiveMessage,Archive,Problem)
%CONVERCEDIRECTEDSAMPLING_HCDSMOEA 收敛性方向采样

%% 代表解选择（基于 APD 的参考向量选择）
ArchivePop = Archive;
[V,~] = UniformPoint(Ncr, Problem.M);

theta = 5;
Selected_idxs = getRepresentativeSolution_HCDS_PS(ArchivePop, V, theta);

% 防御性处理
Selected_idxs = Selected_idxs(:);
Selected_idxs = Selected_idxs(~isnan(Selected_idxs) & Selected_idxs >= 1 & Selected_idxs <= length(ArchivePop));

% 如果选出来的数量不足 Ncr，则补齐
if length(Selected_idxs) < Ncr
    all_idx  = (1:length(ArchivePop))';
    rest_idx = setdiff(all_idx, Selected_idxs, 'stable');
    need_num = Ncr - length(Selected_idxs);
    if ~isempty(rest_idx)
        add_num = min(need_num, length(rest_idx));
        Selected_idxs = [Selected_idxs; rest_idx(randperm(length(rest_idx), add_num))];
    end
end

% 最终代表解数
Ncr_real = min(Ncr, length(Selected_idxs));

ArchiveDecs = Archive.decs;
ConvRepX    = ArchiveDecs(Selected_idxs(1:Ncr_real), :);

%% 采样方向生成
Upper     = Problem.upper;
Lower     = Problem.lower;
Direction = [ConvRepX - repmat(Lower,Ncr_real,1); repmat(Upper,Ncr_real,1) - ConvRepX];

%% 步长生成
OldObjs = OldPopulation.objs;
Objs    = Population.objs;

OldObjs_min = min(OldObjs, [], 1);
Objs_min    = min(Objs, [], 1);

if any(Objs_min < OldObjs_min)
    % 稳步收敛阶段
    Steps = randn(1, 2*Ns);
else
    % 跳出局部收敛
    Steps = trnd(1, 2*Ns, 1)';
end

%% 采样
SamplingSolutions = [];
Intervalmax = norm(Upper - Lower);

for i = 1:Ncr_real
    dir1 = Direction(i, :);
    dir2 = Direction(Ncr_real+i, :);

    n1 = norm(dir1);
    n2 = norm(dir2);

    if n1 < 1e-12
        dir1 = zeros(1, Problem.D);
    else
        dir1 = dir1 / n1;
    end

    if n2 < 1e-12
        dir2 = zeros(1, Problem.D);
    else
        dir2 = dir2 / n2;
    end

    for j = 1:Ns
        PopX = ConvRepX(i, :) + Steps(j) * Intervalmax * dir1;
        PopX = max(min(PopX, Problem.upper), Problem.lower);
        SampleSolutiontemp = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions, SampleSolutiontemp];
    end

    for j = (Ns+1):2*Ns
        PopX = ConvRepX(i, :) + Steps(j) * Intervalmax * dir2;
        PopX = max(min(PopX, Problem.upper), Problem.lower);
        SampleSolutiontemp = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions, SampleSolutiontemp];
    end
end

end