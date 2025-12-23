function Population = UpdateCHP(Population, N_CHP, CVmax, tolerance)
% The Constraint-handling population

%------------------------------- Copyright --------------------------------
% Copyright (c) 2023 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

% This function is written by Zhe Liu
    %% Fitness calculation
    PopCon = Population.cons;
    CV = sum(max(0,PopCon),2);    
    NormCV = CV / (CVmax + 1e-6);
    Qualified = NormCV <= max(0, tolerance - 1e-4);
    if sum(Qualified) <= N_CHP
        [~,index] = sort(NormCV);
        Next(index(1:N_CHP)) = true;
        Population = Population(Next);
    else
        Population = Population(Qualified);
        NormCV = NormCV(Qualified);
        PopObj = Population.objs;   
        if tolerance > 0
            NewObj = [PopObj,NormCV];
        else
            NewObj = PopObj;
        end
        [~, M] = size(NewObj);
        Dominated = DominationCal(NewObj, 0);           
        PenaltyValue = sum(Dominated, 2);
        Next = PenaltyValue == 0;

    %% Ranking and environmental selection
        if sum(Next) <= N_CHP
            [~,index] = sort(PenaltyValue);
            Next(index(1:N_CHP)) = true;
            Population = Population(Next);
        elseif sum(Next) > N_CHP         
            Population      = Population(Next); 
            NewObj = NewObj(Next,:);
            PopObj = NewObj;            
            zmin     = min(PopObj, [], 1) - 1e-6;
            zmax     = max(PopObj, [], 1);             
            PopObj   = (PopObj - zmin) ./ (zmax - zmin);            
            Distance = sqrt(sum(PopObj.^2, 2));
            [W, N_W]   = UniformPoint(N_CHP, M); 
            Angle_Pop_to_W = sin(acos(1 - pdist2(W, PopObj, 'cosine')));
            NewPopulation_index = zeros(1, N_W);
            for i = 1 : N_W
                Fitness   = Distance' .* Angle_Pop_to_W(i,:);
                [~,index] = min(Fitness);
                NewPopulation_index(i) = index;
            end
            NewPopulation_index = unique(NewPopulation_index);
            P = length(NewPopulation_index);               
            NewPopulation_index = [NewPopulation_index, unidrnd(P, [1, N_CHP - P])];
            Population = Population(NewPopulation_index);           
        end
        
    end
end 