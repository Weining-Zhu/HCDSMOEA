function [idC, ulC, sampI] = SpaceSampling_HCDS_IL(Problem, P, sN, cN, V, idC, ulC, theta, thetaC)
sampI = [];
Decs = P.decs;
N = Problem.N;
Upper = Problem.upper; 
Lower = Problem.lower;
r = rand;
if r >= theta
    SC = zeros(sN, 1);
    if (max(ulC)-min(ulC)) > thetaC
        [~,sorted_index] = sort(ulC);
        SC = sorted_index(1:sN);     
    else
        SC = randperm(size(V, 1), sN);
    end
    ulC(SC) = ulC(SC) + 1;
    SV = V(SC, :);
    guidIIndex = getRepresetativeSolution_HCDS_IL(P, SV);
    guidI = Decs(guidIIndex, :);
    Directnorm = [sqrt(sum((guidI - repmat(Lower,sN,1)).^2,2));sqrt(sum((guidI - repmat(Upper,sN,1)).^2,2))];
    Direction  = [guidI - repmat(Lower,sN,1);guidI - repmat(Upper,sN,1)]./repmat(Directnorm,1,Problem.D);
    Intervalmax     = sqrt(sum((Upper-Lower).^2,2));
    Intervalmin       = 0;
    sN              = 2*sN;
    RandSample      = Intervalmin + rand(cN,sN)*(Intervalmax-Intervalmin);
    sampI  = GenerateSampleSolution(Problem,RandSample,Direction);
    
else
    SC = zeros(2*sN, 1);
    if (max(idC) - min(idC)) > thetaC
        [~,sorted_index] = sort(idC);
        SC = sorted_index(1:2*sN);  
    else
        SC = randperm(size(V, 1), 2*sN);
    end
    idC(SC) = idC(SC) + 1;
    SV = V(SC, :);
    guidIIndex = getRepresetativeSolution_HCDS_IL(P, SV);
    if mod(length(guidIIndex), 2) ~= 0
        guidIIndex(end) = [];
    end

    valid = false;
    while ~valid
        shuffledIndex = guidIIndex(randperm(length(guidIIndex)));
        pairings = reshape(shuffledIndex, 2, []);
        startPointsIndex = pairings(1, :);
        endPointsIndex = pairings(2, :);

        % 获取实际的解
        startPoints = reshape([P(startPointsIndex).dec], [], length(startPointsIndex))';
        endPoints   = reshape([P(endPointsIndex).dec], [], length(endPointsIndex))';
        Directions  = endPoints - startPoints;

        valid = ~any(all(Directions == 0, 2));
    end
    
%     disp(pairings);
    for j = 1:size(pairings, 1)
       startPoint =  Decs(pairings(j, 1), :);
       endPoint = Decs(pairings(j, 2), :);
       sampI = [sampI, GenerateSampleSolution2(Problem, P, startPoint, endPoint, cN)];
    end
    
end


end



function SampleSolution = GenerateSampleSolution(Problem,RandSample,Direct)
% Generate some sample solutions along with the guiding directions

   [Ns,Nw] = size(RandSample);
   Nw = Nw/2;
   SampleSolution = [];
   for i = 1:Ns
       PopX = [repmat(Problem.lower,Nw,1) + repmat(RandSample(i,1:Nw)',1,Problem.D).* Direct(1:Nw,:);...
           repmat(Problem.upper,Nw,1) + repmat(RandSample(i,Nw+1:end)',1,Problem.D).* Direct(Nw+1:end,:)];
       PopX = max(min(repmat(Problem.upper,size(PopX,1),1),PopX),repmat(Problem.lower,size(PopX,1),1));
       SampleSolutiontemp = Problem.Evaluation(PopX);
       SampleSolution = [SampleSolution,SampleSolutiontemp];
   end
end

function SampleSolution = GenerateSampleSolution2(Problem, P, startPoint, endPoint, cN)
SampleSolution = [];
Decs = P.decs;
Upper = Problem.upper; 
Lower = Problem.lower;
Direction = endPoint - startPoint;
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
valid_t_min = t_min(Direction ~= 0);  % 只考虑非零维度
valid_t_max = t_max(Direction ~= 0);  % 只考虑非零维度
t_final_min = max(valid_t_min);
t_final_max = min(valid_t_max);

% disp(size(startPoint));
% disp(size(t_final_min));
% disp(size(t_final_max));
% disp(Direction);
intersectionPoint1 = startPoint + t_final_min .* Direction;  % 交点 1
intersectionPoint2 = startPoint + t_final_max .* Direction;  % 交点 2

lambda = rand(cN, 1);
PopX = repmat(intersectionPoint1, cN, 1) + repmat(lambda, 1, Problem.D).* repmat((intersectionPoint2 - intersectionPoint1), cN, 1);
PopX = max(min(repmat(Problem.upper,size(PopX,1),1),PopX),repmat(Problem.lower,size(PopX,1),1));
SampleSolutiontemp = Problem.Evaluation(PopX);
SampleSolution = [SampleSolution, SampleSolutiontemp];

end