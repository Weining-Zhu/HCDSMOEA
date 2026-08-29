function Offsprings = DEOperator_HCDSMOEA(Population, SamplingSolution, Problem)
%DEBEST1 此处显示有关此函数的摘要
%   此处显示详细说明
PopulationDecs = Population.decs;
SamplingSolutionDecs = SamplingSolution.decs;
N = Problem.N;
r1 = randi([1, size(SamplingSolutionDecs, 1)], N, 1);
r2 = randi([1, size(SamplingSolutionDecs, 1)], N, 1);
Offsprings = [];
for i = 1:N
    PopX = OperatorDE(Problem, PopulationDecs(i, :), SamplingSolutionDecs(r1(i), :), SamplingSolutionDecs(r2(i), :));
    Offspring = Problem.Evaluation(PopX);
    Offsprings = [Offsprings, Offspring];
end

end

