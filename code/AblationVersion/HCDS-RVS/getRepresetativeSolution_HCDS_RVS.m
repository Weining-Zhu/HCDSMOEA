function guidIIndex = getRepresetativeSolution_HCDS_RVS(P, V)
Obj = P.objs;
guidIIndex = zeros(size(V, 1), 1);
AssignIndex = zeros(size(Obj, 1), 1);
AssignAngle = zeros(size(Obj, 1), 1);
flag = zeros(size(Obj, 1), 1);
np = size(Obj,1);
Objs = (Obj-repmat(min(Obj),np,1))./(repmat(max(Obj),np,1)-repmat(min(Obj),np,1)+(1e-5));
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
                Dot = V(i, :) .* Objs(j, :);
                Norm = norm(V(i, :)) * norm(Objs(j, :));
                cos_theta = Dot / Norm;
                if cos_theta > max_cos
                    max_cos = cos_theta;
                    max_index = j;
                end
            end
        end
        guidIIndex(i) = max_index;
        flag(max_index) = 1;
    end
end


end

