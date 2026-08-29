function Population = EnvironmentalSelection_HCDS_PS(Problem, P, V)
% Decs = P.decs;
% [~, ia, ~] = unique(Decs, 'rows', 'stable');
% P = P(ia);
N = Problem.N;
NDFront = NDSort(P.objs, N);
F1 = find(NDFront == 1);
numF1 = length(F1);

if numF1 > N
    Index = getRepresentativeSolution_HCDS_PS(P(F1), V, 1);
    Population = P(F1(Index));
else
    sV = getRelatedV(P,F1, V);
    rV = V;
    rV(sV, :) = [];
    otherFront = find(NDFront ~= 1);
    rP = P(otherFront);
    Index = getRepresentativeSolution_HCDS_PS(rP, rV, 1);
    Index = [Index', F1];
    Population = P(Index);
end


end

function relatedV = getRelatedV(P, Index, V)
    Objs = P.objs;
    Objs = Objs(Index, :);
    relatedV = zeros(length(Index), 1);
    for i = 1:size(Objs, 1)
        Dot = repmat(Objs(i, :), size(V, 1), 1) .* V;
        Dot = sum(Dot, 2);
        normObjs = repmat(sqrt(sum(Objs(i, :).^2)), size(V, 1), 1);
        normV = sqrt(sum(V.^2, 2));
        cosValue = Dot./(normObjs.* normV);
        [~, max_index] = max(cosValue);
        relatedV(i) = max_index;
    end
end
