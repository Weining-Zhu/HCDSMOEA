function Offsprings = ReproductionOperator_HCDS_PS(Problem, Population)
N = Problem.N;
Decs = Population.decs;
Offsprings = [];
for i = 1:N
    index1 = randi(N);
    index2 = randi(N);
    PopX = SBXPM_HCDS_PS(Decs(index1, :), Decs(index2, :), Problem);
    Offspring = Problem.Evaluation(PopX);
    Offsprings = [Offsprings, Offspring];
end

end

