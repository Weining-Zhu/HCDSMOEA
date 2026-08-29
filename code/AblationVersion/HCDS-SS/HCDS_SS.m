classdef HCDS_SS < ALGORITHM
% <2021> <multi> <real/integer> <large/none>
% Nc --- 10 --- Cluster number
% Ns --- 30 --- The number of random sampling along each guiding direction

   methods
        function main(Algorithm,Problem)
            %% Parameter settings
            M = Problem.M;
            [Nc,Ns] = Algorithm.ParameterSet(10,30);
            Ncr = Nc;
            Ndr = 2*Nc;
            [sN,cN] = Algorithm.ParameterSet(M+10,30);
            theta = 0.8;
            thetaC = 2;
            
            %% Initialization
            Population = Problem.Initialization();
            Archive = Population;
            ArchiveMessage = InitArchiveMessage(Archive);
            
            %% LSMaOEA初始化
            [V,~]   = UniformPoint(Problem.N,Problem.M);
            idC = zeros(size(V, 1),1);
            ulC = zeros(size(V, 1),1);
            
            %% Optimization
            while Algorithm.NotTerminated(Population)
                [idC, ulC, ConverceSamplingSolution] = SpaceSampling_HCDS_SS(Problem, Population, sN, cN, V, idC, ulC, theta, thetaC);
                DiversitySamplingSolution = DiversitySampling_HCDS_SS(Population, Archive,ArchiveMessage,Ndr,Ns,Problem);
                Population = subIBEA_HCDS_SS([Population,ConverceSamplingSolution, DiversitySamplingSolution],Problem.N,0.05);
                [Archive, ArchiveMessage] = ArchiveUpdate_HCDS_SS(Archive, ArchiveMessage, Population, Problem);
            end
        end
    end
end

function ArchiveMessage = InitArchiveMessage(Archive)
    Gen = ones(size(Archive.decs, 1), 1);
    ArchiveMessage.Gen = Gen;
    SelectTimes = ones(size(Archive.decs, 1), 1);
    ArchiveMessage.SelectTimes = SelectTimes;
end
