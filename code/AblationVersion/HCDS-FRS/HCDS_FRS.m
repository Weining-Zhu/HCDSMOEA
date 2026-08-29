classdef HCDS_FRS < ALGORITHM
% <2021> <multi> <real/integer> <large/none>
% Nc --- 10 --- Cluster number
% Ns --- 30 --- The number of random sampling along each guiding direction

   methods
        function main(Algorithm,Problem)
            %% Parameter settings
            [Nc,Ns] = Algorithm.ParameterSet(10,30);
            Ncr = Nc;
            Ndr = 2*Nc;
            %% Initialization
            Population = Problem.Initialization();
            Archive = Population;
            ArchiveMessage = InitArchiveMessage(Archive);
            OldPopulation = Population;
            
            %% Optimization
            while Algorithm.NotTerminated(Population)
%                 disp("conBegin");
                ConverceSamplingSolution = ConverceSampling_HCDS_FRS(OldPopulation,Population,Ncr,Ns,ArchiveMessage,Archive,Problem);
%                 disp("conend");
%                 disp("divBegin");
                DiversitySamplingSolution = DiversitySampling_HCDS_FRS(Population, Archive,ArchiveMessage,Ndr,Ns,Problem);
                OldPopulation = Population;
                Population = subIBEA_HCDS_FRS([Population,ConverceSamplingSolution, DiversitySamplingSolution],Problem.N,0.05);
                [Archive, ArchiveMessage] = ArchiveUpdate_HCDS_FRS(Archive, ArchiveMessage, Population, Problem);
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
