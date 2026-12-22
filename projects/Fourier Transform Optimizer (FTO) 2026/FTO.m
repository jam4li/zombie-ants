function [BestCost, BestSol, convergence_curve] = FTO(nPop, MaxIt, VarMin, VarMax, nVar, fobj)
    disp('FTO is now tackling your problem');
    %% Initialization
    pop = initialization(nPop, nVar, VarMax, VarMin);
    cost = zeros(nPop, 1);
    convergence_curve = zeros(MaxIt, 1);
    for i = 1:nPop
        cost(i) = fobj(pop(i,:));
    end
    [BestCostVal, bestIdx] = min(cost);
    BestSol = pop(bestIdx, :);
    BestCost = zeros(1, 1);
    nElite = ceil(0.1 * nPop);
    [~, sortedIdx] = sort(cost);
    elite = pop(sortedIdx(1:nElite), :);
    beta = 1.5;
    sigma = (gamma(1+beta)*sin(pi*beta/2) / (gamma((1+beta)/2)*beta*2^((beta-1)/2)))^(1/beta);
    alpha0 = 0.1;
    for it = 1:MaxIt
        alpha = alpha0 / (1 + 0.05 * it);
        Kc = floor(nVar * (1 - it / MaxIt));
        for i = 1:nPop
            x = pop(i, :);
            X = fft(x);
            %% Differential Frequency Mixing
            r1 = randi([1, nPop]); r2 = randi([1, nPop]);
            while r1 == r2 || r1 == i || r2 == i
                r1 = randi([1, nPop]); r2 = randi([1, nPop]);
            end
            X_diff = fft(pop(r1,:) - pop(r2,:));
            F = 0.5;
            X(1:Kc) = X(1:Kc) + F * X_diff(1:Kc);
            %% Levy Flight
            u = randn(1, Kc) * sigma;
            v = randn(1, Kc);
            step = u ./ abs(v).^(1 / beta);
            step_full = zeros(1, nVar);
            step_full(1:Kc) = step;
            X = X .* (1 + alpha * step_full);
            %% Frequency Filtering
            cutoff = 0.9 - 0.8 * (it / MaxIt);
            H = frequency_filter(nVar, 'low', cutoff);
            X = X .* H;
            X(Kc+1:end) = 0;
            %% OL Operation
            OL = OL_operation(nVar, real(ifft(X)), BestCostVal, fobj, VarMin, VarMax);
            X_OL = fft(OL);
            X = (X + X_OL) / 2;
            %% RUN Search Injection
            Xavg = mean(pop);
            gama = rand .* (pop(i,:) - rand(1,nVar).*(VarMax - VarMin)) .* exp(-4 * it / MaxIt);
            Stp = rand(1,nVar) .* ((BestSol - rand .* Xavg) + gama);
            DelX = 2 * rand(1,nVar) .* abs(Stp);
            SM = RungeKutta(pop(i,:), BestSol, DelX);
            SF = 2 * (0.5 - rand) * 20 * exp(-(12 * (it / MaxIt)));
            Xm = 0.5 * (pop(i,:) + BestSol);
            X_RUN = Xm + SF .* SM;
            X_RUN = fft(X_RUN);
            X = (X + X_RUN) / 2;
            %% ===== Back to Time Domain =====
            newX = real(ifft(X));
            % Ensure bounds are vectors
            if isscalar(VarMin)
            VarMin = VarMin * ones(1, nVar);
            end
            if isscalar(VarMax)
            VarMax = VarMax * ones(1, nVar);
            end
            rho = 0.8;
            below = newX < VarMin;
            above = newX > VarMax;
            % Apply damped reflection
            newX(below) = VarMin(below) + rho .* (VarMin(below) - newX(below));
            newX(above) = VarMax(above) - rho .* (newX(above) - VarMax(above));
            % --- Smoothing ---
            w = 3;
            kernel = ones(1, w) / w;
            pad = floor(w/2);
            padded = padarray(newX, [0 pad], 'symmetric');
            smoothed = conv(padded, kernel, 'same');
            newX_feas = smoothed(pad+1:end-pad);
            % --- Selection ---
            origX = pop(i,:);
            cost_orig = fobj(origX);
            cost_feas = fobj(newX_feas);
            if cost_feas <= cost_orig
                candidate = newX_feas;
                newCost = cost_feas;
            else
                candidate = origX;
                newCost = cost_orig;
            end
            % --- Update ---
            if newCost < cost(i)
                pop(i,:) = candidate;
                cost(i) = newCost;
                if newCost < BestCostVal
                    BestSol = candidate;
                    BestCostVal = newCost;
                end
            end
        end
        %% Elitism
        [~, idx] = sort(cost, 'descend');
        pop(idx(1:nElite), :) = elite;
        for i = 1:nElite
            cost(idx(i)) = fobj(elite(i,:));
        end
        %% OL on Elites
        for i = 1:nElite
            OL = OL_operation(nVar, elite(i,:), BestCostVal, fobj, VarMin, VarMax);
            fitness2 = fobj(OL);
            if fitness2 < BestCostVal
                elite(i,:) = OL;
                BestCostVal = fitness2;
                BestSol = OL;
            end
        end
        %% RUN Search Mechanism after Elites
        Xavg = mean(pop);
        f = 20 * exp(-(12 * (it / MaxIt)));
        SF = 2 * (0.5 - rand(1, nPop)) * f;
        for i = 1:nPop
            [~, ind_l] = min(cost);
            lBest = pop(ind_l,:);
            [A, B, C] = RndX(nPop, i);
            [~, ind1] = min(cost([A B C]));
            gama = rand .* (pop(i,:) - rand(1,nVar).*(VarMax - VarMin)) .* exp(-4 * it / MaxIt);
            Stp = rand(1,nVar) .* ((BestSol - rand .* Xavg) + gama);
            DelX = 2 * rand(1,nVar) .* abs(Stp);
            if cost(i) < cost(ind1)
                Xb = pop(i,:);
                Xw = pop(ind1,:);
            else
                Xb = pop(ind1,:);
                Xw = pop(i,:);
            end
            SM = RungeKutta(Xb, Xw, DelX);
            L = rand(1,nVar) < 0.5;
            Xc = L .* pop(i,:) + (1-L) .* pop(A,:);
            Xm = L .* BestSol + (1-L) .* lBest;
            r = 2*randi([0,1],1,nVar)-1;
            g = 2 * rand;
            mu = 0.5 + 0.1 * randn(1,nVar);
            if rand < 0.5
                Xnew = (Xc + r .* SF(i) .* g .* Xc) + SF(i).*SM + mu.*(Xm - Xc);
            else
                Xnew = (Xm + r .* SF(i) .* g .* Xm) + SF(i).*SM + mu.*(pop(A,:) - pop(B,:));
            end
            FU = Xnew > VarMax; FL = Xnew < VarMin;
            Xnew = (Xnew .* (~(FU + FL))) + VarMax .* FU + VarMin .* FL;
            newCost = fobj(Xnew);
            if newCost < cost(i)
                pop(i,:) = Xnew;
                cost(i) = newCost;
                if newCost < BestCostVal
                    BestSol = Xnew;
                    BestCostVal = newCost;
                end
            end
        end
        BestCost = BestCostVal;
        convergence_curve(it) = BestCostVal;
    end
end
% === Frequency Filter Function ===
function H = frequency_filter(nVar, type, cutoff)
    % Create frequency domain filter (normalized: 0 to 1)
    f = linspace(0, 1, nVar);
    switch lower(type)
        case 'low'
            H = double(f <= cutoff);
        case 'high'
            H = double(f >= cutoff);
        case 'band'
            H = double(f >= cutoff(1) & f <= cutoff(2));
        otherwise
            H = ones(1, nVar); % no filtering
    end
end
% === Random Index Generator ===
function [A, B, C] = RndX(nPop, i)
    Qi = randperm(nPop);
    Qi(Qi == i) = [];
    A = Qi(1); B = Qi(2); C = Qi(3);
end
function [individual,EFs]=OL_operation(n_d,indi_temp,gbest,objfun,lb,ub)
EFs=0;
t(1,:)=indi_temp(1,:)+rand()*(gbest(1,:)-indi_temp(1,:));%Convergence
Flag4ub=t(1,:)>ub;
Flag4lb=t(1,:)<lb;
t(1,:)=(t(1,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
value_space=[indi_temp(1,:)',t(1,:)'];
indi_best_combine=zeros(1,n_d);
%  get the corrsponing OA table
[factor_num,level_num]=size(value_space);
strength_num = floor(log2(factor_num))+1;
sample_OA=zeros(level_num^strength_num,factor_num);
table_OA=orthogonal_design(factor_num,level_num,strength_num);
% get the design points in real scaling
for ii=1:level_num^strength_num
    for jj=1:factor_num
        sample_OA(ii,jj)=value_space(jj,table_OA(ii,jj)+1);
    end
end
[row,col]=size(sample_OA);
for id=1:row
    individual_temp = sample_OA(id,1:n_d);
    fv=objfun(individual_temp);
    EFs = EFs+1;
    sample_OA(id,col+1) = fv;
end
for column=1:col
    level=zeros(1,2);
    level_one=0;
    level_two=0;
    best_combine=sample_OA(:,[column col+1]);
    for subrow=1:row
        if best_combine(subrow,1)==value_space(column,1)
            level(1,1)=level(1,1)+best_combine(subrow,2);
            level_one=level_one+1;
        else
            level(1,2)=level(1,2)+best_combine(subrow,2);
            level_two=level_two+1;
        end
    end
    if level(1,1)/level_one<=level(1,2)/level_two
        indi_best_combine(1,column)=value_space(column,1);
    else
        indi_best_combine(1,column)=value_space(column,2);
    end
end
sort_sample = sortrows(sample_OA,col+1);
indi_temp(1,:) = sort_sample(1,1:col);
if objfun(indi_temp)>=objfun(indi_best_combine)
    individual=indi_best_combine;
else
    individual=indi_temp;
end
end
function table_OA=orthogonal_design(factor_num,level_num,strength_num)
% input: factor_num : the number of factors
%              level_num  : the number of levels (all factors have the same level number)
%              strength_num: the strength number
% output: table_OA  : the corrsponding orthogonal design table with size of
%                    N * FactorNum (N=LevelNum^StrengthNum).
% ------------------------------------------------------------------------
% Note: This is not a complete orthogonal design tables, only the cases that
%        all factors have the same levels are considers.
% Note:  Only level number {2,3,4,5,7,8,9} are considered.
% Note:  The number of designs is N=LevelNum^StrengthNum, and can be high
%        as hundreds and thousands, which is suitable for engineering
%        approxmation.
% ------------------------------------------------------------------------
% ------------------------------------------------------------------------
% check the strength_num is big enough
if (level_num^strength_num-1)/(level_num-1) < factor_num
    error('the strength_num is too small to contain all the factors')
end
% ------------------------------------------------------------------------
% initial the table value
t = level_num;
u = strength_num;
q=(t^u-1)/(t-1);
Table=zeros(t^u,q);
% ------------------------------------------------------------------------
% first step, the basic columns
basic_column=zeros(1,u);
for ii=1:u
    basic_column(ii)=(t^(ii-1)-1)/(t-1)+1;
    Table(:,basic_column(ii))=select_column(t,u,ii);       % t^i column
end
% ------------------------------------------------------------------------
%  second step, the mutual columns 
% adding table
add_matrix = add_table(t);              
% multiplying table
multiply_matrix=multiply_table(t);           
for ii=1:u-1
    % the basic column is i+1
    for jj=1:(t^ii-1)/(t-1)
        for k=1:t-1
            % the mutual column between two basic column is formed by
            % mutual the  basic column to all the former columns
            Table(:,basic_column(ii+1)+(jj-1)*(t-1)+k)=mutual(Table(:,jj),Table(:,basic_column(ii+1)),k,add_matrix,multiply_matrix);
        end
    end
end
% ------------------------------------------------------------------------
% randomly choose factor_num column from Table
p=randperm(size(Table,2));
table_OA=Table(:,p(1:factor_num));
end
function y = select_column(t,u,ui)
% ------------------------------------------------------------------------
% input : t the number of levels
%              u  the strength number
% output : the ui orthogonal column
% ------------------------------------------------------------------------
y=zeros(t^u,1);
% the number of levels
for i=1:t
    for j=1:t^(ui-1)
        %   the j level has t^(ui-1)  continuously blocks
        %   the index of each block has distance t^(u-1)-t^(u-ui)
        %   so each block has t^(u-ui) columns
        y((i-1)*t^(u-ui)+1+(j-1)*t^(u-ui)*t:i*t^(u-ui)+(j-1)*t^(u-ui)*t)=i-1;
    end
    
end
end
function y =mutual(a,b,k,add_matrix,multiply_matrix)
% ------------------------------------------------------------------------
% the default is :a*k+b
%  b is basic column
% ------------------------------------------------------------------------
l=length(a);
y=zeros(l,1);
for i=1:l
    y(i)=add_matrix(multiply_matrix(k+1,a(i)+1)+1,b(i)+1);
end
end
function add_matrix=add_table(t)
switch t
    case 2
        add_matrix=...
            [0	1;
            1	0];
    case 3
        add_matrix=...
            [0	1	2
            1	2	0
            2	0	1];
    case 4
        add_matrix=...
            [0	1	2	3;
            1	0	3	2;
            2	3	0	1;
            3	2	1	0];
    case 5
        add_matrix=...
            [0	1	2	3	4;
            1	2	3	4	0;
            2	3	4	0	1;
            3	4	0	1	2;
            4	0	1	2	3];
    case 7
        add_matrix= ...
            [0	1	2	3	4	5	6;
            1	2	3	4	5	6	0;
            2	3	4	5	6	0	1;
            3	4	5	6	0	1	2;
            4	5	6	0	1	2	3;
            5	6	0	1	2	3	4;
            6	0	1	2	3	4	5];
    case 8
        add_matrix=...
            [0	1	2	3	4	5	6	7;
            1	0	6	4	3	7	2	5;
            2	6	0	7	5	4	1	3;
            3	4	7	0	1	6	5	2;
            4	3	5	1	0	2	7	6;
            5	7	4	6	2	0	3	1;
            6	2	1	5	7	3	0	4;
            7	5	3	2	6	1	4	0];
    case 9
        add_matrix=...
            [0	1	2	3	4	5	6	7	8;
            1	5	8	4	6	0	3	2	7;
            2	8	6	1	5	7	0	4	3;
            3	4	1	7	2	6	8	0	5;
            4	6	5	2	8	3	7	1	0;
            5	0	7	6	3	1	4	8	2;
            6	3	0	8	7	4	2	5	1;
            7	2	4	0	1	8	5	3	6;
            8	7	3	5	0	2	1	6	4];
end
end
function multiply_matrix=multiply_table(t)
switch t
    case 2
        multiply_matrix=...
            [0	0;
            0	1];
    case 3
        multiply_matrix=...
            [0	0	0;
            0    1	  2;
            0   2	1];
    case 4
        multiply_matrix=...
            [0	0	0	0;
            0	 1	 2	 3;
            0	2	3	1;
            0	3	1	2];
    case 5
        multiply_matrix=...
            [0	0	0	0	0;
            0	1	2	3	4;
            0	2	4	1	3;
            0	3	1	4	2;
            0	4	3	2	1];
    case 7
        multiply_matrix= ...
            [0	0	0	0	0	0	0;
            0  1	2	3	4	5	6;
            0	 2	4	6	1	3	5;
            0	 3	6	2	5	1	4;
            0	 4	1	5	2	6	3;
            0	 5	3	1	6	4	2;
            0	 6	5	4	3	2	1];
    case 8
        multiply_matrix=...
            [0	0	0	0	0	0	0	0;
            0	1	2	3	4	5	6	7;
            0	2	3	4	5	6	7	1;
            0	3	4	5	6	7	1	2;
            0	4	5	6	7	1	2	3;
            0	5	6	7	1	2	3	4;
            0	6	7	1	2	3	4	5;
            0	7	1	2	3	4	5	6];
    case 9
        multiply_matrix=...
            [0	0	0	0	0	0	0	0	0;
            0	1	2	3	4	5	6	7	8;
            0	2	3	4	5	6	7	8	1;
            0	3	4	5	6	7	8	1	2;
            0	4	5	6	7	8	1	2	3;
            0	5	6	7	8	1	2	3	4;
            0	6	7	8	1	2	3	4	5;
            0	7	8	1	2	3	4	5	6;
            0	8	1	2	3	4	5	6	7];
end
end
function SM=RungeKutta(XB,XW,DelX)
dim=size(XB,2);
C=randi([1 2])*(1-rand);
r1=rand(1,dim);
r2=rand(1,dim);
K1 = 0.5*(rand*XW-C.*XB);
K2 = 0.5*(rand*(XW+r2.*K1.*DelX/2)-(C*XB+r1.*K1.*DelX/2));
K3 = 0.5*(rand*(XW+r2.*K2.*DelX/2)-(C*XB+r1.*K2.*DelX/2));
K4 = 0.5*(rand*(XW+r2.*K3.*DelX)-(C*XB+r1.*K3.*DelX));
XRK = (K1+2.*K2+2.*K3+K4);
SM=1/6*XRK;
end