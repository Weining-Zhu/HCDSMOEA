function SamplingSolutions = ConverceSampling_HCDSMOEA(OldPopulation,Population,Ncr,Ns,ArchiveMessage,Archive, Problem)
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
Direction = [ConvRepX - repmat(Lower,Ncr,1);ConvRepX - repmat(Upper,Ncr,1)];

%% 步长方差生成
TotalGen = sum(Gen);
Sigma2 = exp(-(Problem.FE/Problem.maxFE + Gen(Selected_idxs)./TotalGen));
Sigma  = sqrt(Sigma2);

%% 采样
SamplingSolutions = [];
for i = 1:Ncr
    Steps = truncated_normal_sample(0, Sigma(i), 1, 2*Ns);
    for j = 1:Ns
        PopX = ConvRepX(i, :) + Steps(j) .* Direction(i, :);
        PopX = max(min(repmat(Problem.upper,size(PopX,1),1),PopX),repmat(Problem.lower,size(PopX,1),1));
        SampleSolutiontemp = Problem.Evaluation(PopX);
        SamplingSolutions = [SamplingSolutions,SampleSolutiontemp];
    end
    for j = (Ns+1):2*Ns
        PopX = ConvRepX(i, :) + Steps(j) .* Direction(Ncr+i, :);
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

%% 截断正态采样
function Samples = truncated_normal_sample(Mu, Sigma, Row, Col)
    Samples = zeros(Row, Col);
    remain = true(Row, Col);
    while any(remain(:))
        NewSamples = Mu + Sigma .* randn(sum(remain(:)), 1);
        valid = NewSamples >= -1 & NewSamples <= 1;
        remainIdx = find(remain);
        Samples(remainIdx(valid)) = NewSamples(valid);
        remain(remainIdx(valid)) = false;
    end
end