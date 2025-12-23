classdef CMOEA_OAS < ALGORITHM
% <2026> <multi/many> <real/binary/permutation><constrained/none>
% CMOEA with objective augmentation search
% k --- 0.8 --- fitness evaluation ratio for switch stage

%------------------------------- Reference --------------------------------

%------------------------------- Copyright --------------------------------
% Copyright (c) 2023 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

% This function is written by Zhe Liu

    methods        
        function main(Algorithm,Problem)
        %% Parameter setting
            k = Algorithm.ParameterSet(0.8);
        %% Generate random population           
            Population          = Problem.Initialization();
            N_CHP = floor(Problem.N/2);
            N_CFP = floor(Problem.N/2);
            CHP = Population(1:N_CHP);
            CFP = Population(N_CHP+1:N_CHP+N_CFP);
            Archive = Population;
            CVmax = max(sum(max(0,Population.cons),2));
            stage = 1;
        %% External archive initialization
            while Algorithm.NotTerminated(Archive)
        %% Optimization
                MatingPool1 = [randperm(length(CFP)),randperm(length(CFP))];
                MatingPool2 = [randperm(length(CHP)),randperm(length(CHP))];
                Offspring1 = OperatorDE(Problem, CFP, CFP(MatingPool1(1:end/2)), CFP(MatingPool1(end/2+1:end)));
                Offspring2 = OperatorDE(Problem, CHP, CHP(MatingPool2(1:end/2)), CHP(MatingPool2(end/2+1:end)));
                CVmax = max([CVmax, max(sum(max(0,CFP.cons),2))]);
                if stage == 1                    
                    tolerance = (1e-4)^(Problem.FE / (k*Problem.maxFE));                                   
                end
                CFP = UpdateCFP([CFP,Offspring1,Offspring2], N_CFP);
                CHP = UpdateCHP([CHP,Offspring1,Offspring2], N_CHP, CVmax,tolerance); 
                Archive = ArchiveUpdate([Archive, CFP, CHP], Problem.N);
                if Problem.FE > k*Problem.maxFE && stage == 1
                    stage = 2;
                    tolerance = 0;        
                end
                if min(sum(max(0,Archive.cons),2)) > 0
                    N_CHP = floor(2*Problem.N/3);
                    N_CFP = floor(Problem.N/3);
                elseif min(sum(max(0,CFP.cons),2)) <= 0
                    N_CHP = floor(Problem.N/3);
                    N_CFP = floor(2*Problem.N/3);
                else
                    N_CHP = floor(2*Problem.N/3);
                    N_CFP = floor(Problem.N/3);
                end
            end
        end
    end
end

