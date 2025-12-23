function Population = UpdateCFP(Population, N)
% The Constraint-free population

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
    PopObj = Population.objs;       
    [~, M] = size(PopObj);
    Dominated = DominationCal(PopObj,0);     
    PenaltyValue = sum(Dominated, 2);
    Next = PenaltyValue <= 0;
    %% Ranking and environmental selection
    if sum(Next) <= N
        [~,index] = sort(PenaltyValue);
        Next(index(1:N)) = true;
        Population = Population(Next);
    elseif sum(Next) > N     
        Population      = Population(Next); 
        PopObj   = Population.objs; 
        [W, N]   = UniformPoint(N, M); 
        zmin     = min(PopObj, [], 1) - 1e-6;
        zmax     = max(PopObj, [], 1); 
        PopObj   = (PopObj - zmin) ./ (zmax - zmin);
        Distance = sqrt(sum(PopObj.^2, 2));
        Angle_Pop_to_W = sin(acos(1 - pdist2(W, PopObj, 'cosine')));
        NewPopulation = [];
        for i = 1 : N
            Fitness   = Distance' .* Angle_Pop_to_W(i,:);
            [~,index] = min(Fitness);
            NewPopulation = [NewPopulation,Population(index)];
        end
        Population = NewPopulation;    
    end       
end 