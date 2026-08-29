classdef HCDSMOEA < ALGORITHM
% <2021> <multi> <real/integer> <large/none>

   methods
        function main(Algorithm,Problem)
            %% Parameter settings
            M=Problem.M;
            [Nc,Ns,theta] = Algorithm.ParameterSet(M,30,0.1);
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
                ConverceSamplingSolution = ConverceSampling_HCDSMOEA(OldPopulation,Population,Ncr,Ns,ArchiveMessage,Archive,Problem);
%                 disp("conend");
%                 disp("divBegin");
                DiversitySamplingSolution = DiversitySampling_HCDSMOEA(Population, Archive,ArchiveMessage,Ndr,Ns,theta,Problem);
                OldPopulation = Population;
                Population = subIBEA([Population,ConverceSamplingSolution, DiversitySamplingSolution],Problem.N,0.05);
                [Archive, ArchiveMessage] = ArchiveUpdate(Archive, ArchiveMessage, Population, Problem);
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
