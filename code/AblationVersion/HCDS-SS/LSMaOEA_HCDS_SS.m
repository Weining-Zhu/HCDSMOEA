classdef LSMaOEA_HCDS_SS < ALGORITHM
% <2025> <multi> <real/integer> <large/none>

    methods
        function main(Algorithm,Problem)
            %% Parameter settings
            M = Problem.M;
            [sN,cN] = Algorithm.ParameterSet(M+10,30);
            theta = 0.8;
            thetaC = 2;
            %% Initialization
            P = Problem.Initialization();
            [V,~]   = UniformPoint(Problem.N,Problem.M);
            idC = zeros(size(V, 1),1);
            ulC = zeros(size(V, 1),1);

            %% Optimization
            while Algorithm.NotTerminated(P)
                [idC, ulC, sampI] = SpaceSampling_HCDS_SS(Problem, P, sN, cN, V, idC, ulC, theta, thetaC);
                O = ReproductionOperator_HCDS_SS(Problem, [sampI, P]);
                P      = EnvironmentalSelection_HCDS_SS(Problem,[sampI,P,O],V);
            end
        end
    end
end