function [Archive, ArchiveMessage] = ArchiveUpdate_HCDS_SRS(Archive, ArchiveMessage, Population, Problem)
Decs = Population.decs;
Objs = Population.objs;
N = size(Objs, 1);
[FrontNo,MaxFNo] = NDSort(Population.objs,Population.cons,Problem.N);
Next = FrontNo < MaxFNo;
CrowdDis = CrowdingDistance(Population.objs,FrontNo);
Last     = find(FrontNo==MaxFNo);
[~,Rank] = sort(CrowdDis(Last),'descend');
Next(Last(Rank(1:Problem.N-sum(Next)))) = true;
NewDecs = zeros(Problem.N, Problem.D);
j = 1;
for i = 1:size(Decs, 1)
    if Next(i)
        NewDecs(j, :) = Decs(i, :);
        j = j + 1;
    end
end

OldDecs = Archive.decs;
Gen = ArchiveMessage.Gen;
NewGen = zeros(Problem.N, 1);
for i = 1:Problem.N
    [flag, index] = ismember(NewDecs(i, :), OldDecs, 'rows');
    if flag
        NewGen(i) = Gen(index) + 1;
    else
        NewGen(i) = 1;
    end
end

ArchiveMessage.Gen = NewGen;
Archive = Problem.Evaluation(NewDecs);
    
end

