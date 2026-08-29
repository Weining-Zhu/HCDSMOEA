function SamplingSolutions = ConverceSampling_HCDS_FRS(OldPopulation,Population,Ncr,Ns,ArchiveMessage,Archive, Problem)
%CONVERCEDIRECTEDSAMPLING_HCDSMOEA 收敛性方向采样

%% 代表解选择
Gen = ArchiveMessage.Gen;
ArchiveDecs = Archive.decs;
Probility = Gen / sum(Gen);
Selected_idxs = weighted_sample_no_replacement(Probility, Ncr);
ConvRepX = zeros(Ncr, Problem.D);
for i = 1:Ncr
    ConvRepX(i, :) = ArchiveDecs(Selected_idxs(i), :);
end

%% 采样方向生成
Upper      = Problem.upper; 
Lower      = Problem.lower;
Direction = [ConvRepX - repmat(Lower,Ncr,1);repmat(Upper,Ncr,1) - ConvRepX];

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
    Steps = trnd(1,2*Ns,1);
end

%% 采样
SamplingSolutions = [];
Intervalmax = sqrt(sum((Upper-Lower).^2,2));
for i = 1:Ncr
    for j = 1:Ns
        PopX = ConvRepX(i, :) + repmat(Steps(j), 1, Problem.D) .* Intervalmax .* (Direction(i, :)/norm(Direction(i, :)));
        PopX = max(min(repmat(Problem.upper,size(PopX,1),1),PopX),repmat(Problem.lower,size(PopX,1),1));
        SampleSolutiontemp = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions,SampleSolutiontemp];
    end
    for j = (Ns+1):2*Ns
        PopX = ConvRepX(i, :) + repmat(Steps(j), 1, Problem.D) .* Intervalmax .* (Direction(Ncr+i, :)/norm(Direction(Ncr+i, :)));
        PopX = max(min(repmat(Problem.upper,size(PopX,1),1),PopX),repmat(Problem.lower,size(PopX,1),1));
        SampleSolutiontemp = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions,SampleSolutiontemp];
    end
end


end

%% 加权不放回抽样
function idx = weighted_sample_no_replacement(weights, k)
    items = 1:length(weights);
    idx = zeros(1, k);
    for i = 1:k
        w = weights / sum(weights);   % 归一化权重
        r = rand();
        select = find(cumsum(w) >= r, 1);
        idx(i) = items(select);
        items(select) = [];
        weights(select) = [];
    end
end

