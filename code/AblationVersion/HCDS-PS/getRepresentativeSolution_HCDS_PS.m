function Selected_idxs = getRepresentativeSolution_HCDS_PS(Population,V,theta)

    NV     = size(V,1);
    PopObj = Population.objs;
    [N,M]  = size(PopObj);

    if N == 0
        Selected_idxs = [];
        return;
    end

    %% 平移目标值
    PopObj = PopObj - repmat(min(Population.objs,[],1),N,1);

    %% 计算每个参考向量与其他参考向量的最小夹角 gamma
    cosine = 1 - pdist2(V,V,'cosine');
    cosine(isnan(cosine)) = 0;
    cosine = min(max(cosine,-1),1);
    cosine(logical(eye(length(cosine)))) = 0;

    gamma = min(acos(cosine),[],2);

    % 防止 gamma 为 0
    gamma(gamma < 1e-12) = 1e-12;

    %% 将每个解关联到最近的参考向量
    Angle = acos(1 - pdist2(PopObj,V,'cosine'));
    Angle(isnan(Angle)) = pi/2;
    Angle = min(max(Angle,0),pi);

    [~,associate] = min(Angle,[],2);

    %% 每个参考向量选一个 APD 最小的解
    Next = zeros(1,NV);
    for i = unique(associate)'
        current = find(associate == i);
        APD = (1 + M*theta*Angle(current,i)/gamma(i)) .* sqrt(sum(PopObj(current,:).^2,2));
        [~,best] = min(APD);
        Next(i) = current(best);
    end

    %% 只保留有效编号
    Selected_idxs = Next(Next ~= 0)';
end