function SamplingSolutions = ConverceSampling_HCDS_RS(OldPopulation,Population,Ncr,Ns,ArchiveMessage,Archive, Problem)
%CONVERCEDIRECTEDSAMPLING_HCDSMOEA 收敛性方向采样

%% 代表解随机选择
ArchiveDecs = Archive.decs;
numArchive = size(ArchiveDecs, 1);

% 防止 Ncr 大于外部档案大小
Ncr = min(Ncr, numArchive);

Selected_idxs = randperm(numArchive, Ncr);
ConvRepX = ArchiveDecs(Selected_idxs, :);

%% 采样方向生成
Upper = Problem.upper; 
Lower = Problem.lower;
Direction = [ConvRepX - repmat(Lower,Ncr,1); repmat(Upper,Ncr,1) - ConvRepX];

%% 步长生成
OldObjs = OldPopulation.objs;
Objs = Population.objs;

OldObjs_min = min(OldObjs);
Objs_min = min(Objs);

if any(Objs_min < OldObjs_min)
    % 稳步收敛阶段
    Steps = randn(1, 2*Ns);
else
    % 跳出局部收敛
    Steps = trnd(1, 2*Ns, 1);
end

%% 采样
SamplingSolutions = [];
Intervalmax = sqrt(sum((Upper - Lower).^2, 2));

for i = 1:Ncr
    norm1 = norm(Direction(i, :));
    norm2 = norm(Direction(Ncr + i, :));

    % 避免零向量方向
    if norm1 == 0
        dir1 = zeros(1, Problem.D);
    else
        dir1 = Direction(i, :) / norm1;
    end

    if norm2 == 0
        dir2 = zeros(1, Problem.D);
    else
        dir2 = Direction(Ncr + i, :) / norm2;
    end

    for j = 1:Ns
        PopX = ConvRepX(i, :) + Steps(j) * Intervalmax .* dir1;
        PopX = max(min(repmat(Problem.upper, size(PopX,1), 1), PopX), repmat(Problem.lower, size(PopX,1), 1));
        SampleSolutiontemp = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions, SampleSolutiontemp];
    end

    for j = (Ns+1):(2*Ns)
        PopX = ConvRepX(i, :) + Steps(j) * Intervalmax .* dir2;
        PopX = max(min(repmat(Problem.upper, size(PopX,1), 1), PopX), repmat(Problem.lower, size(PopX,1), 1));
        SampleSolutiontemp = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions, SampleSolutiontemp];
    end
end

end