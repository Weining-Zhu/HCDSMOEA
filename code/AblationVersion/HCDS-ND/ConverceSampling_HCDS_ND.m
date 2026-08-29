function SamplingSolutions = ConverceSampling_HCDS_ND(OldPopulation,Population,Ncr,Ns,ArchiveMessage,Archive, Problem)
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

%% 步长生成（替换为 DGEA 风格的方向投影方差步长生成）
PopDec = Population.decs;
[N, D] = size(PopDec);

% 利用非支配排序得到 FrontNo，用于仿照 DGEA 中的 sigma 放缩项
FrontNo = NDSort(Population.objs, N);
domiN   = sum(FrontNo > 1);

Intervalmax = sqrt(sum((Upper-Lower).^2,2));

% 估计各个采样方向上的投影标准差，并汇总成统一步长分布参数
sigma_all = zeros(2*Ncr,1);
for i = 1 : 2*Ncr
    dir_norm = norm(Direction(i,:));
    if dir_norm < 1e-12
        sigma_all(i) = 0;
        continue;
    end
    
    Direct = Direction(i,:) / dir_norm;
    if i <= Ncr
        startP = ConvRepX(i,:);
    else
        startP = ConvRepX(i-Ncr,:);
    end
    
    lambda = (PopDec - repmat(startP,N,1)) * Direct';
    sigma  = std(lambda) * (1 + ((domiN+1)/N)^1);
    
    % 由于原采样公式中 step 还要乘 Intervalmax 和单位方向，
    % 这里把 sigma 换算到无量纲步长尺度上
    sigma_all(i) = sigma / Intervalmax;
end

% 为保持后续采样部分不变，这里仍生成一个长度为 2*Ns 的 Steps 向量
sigma_step = mean(sigma_all(~isnan(sigma_all) & ~isinf(sigma_all)));
if isempty(sigma_step) || sigma_step <= 1e-12
    sigma_step = 1e-6;
end
Steps = normrnd(0, sigma_step, [1, 2*Ns]);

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