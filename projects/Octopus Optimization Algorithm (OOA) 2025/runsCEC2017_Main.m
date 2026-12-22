clear
clc
close all
global initial_fla
addpath(genpath(pwd));
pop_size=30;   %Population size
max_iter=500;   %Iteration
   
run = 30;
RESULT=[];   %Record various statistical indicators
F = [1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30];%CEC2017
variables_no = 10; % 10, 30, 50, 100 Dim of CEC2017
disp(['The function being counted has a dimension of ',num2str(variables_no),' of CEC2017'])
for func_num = 1:length(F)   
    % Display the comprehensive results
    disp(['F',num2str(F(func_num)),' Function calculation result:'])
    num=F(func_num);
    lower_bound=-100;
    upper_bound=100;
    fhd=str2func('cec17_func');
    resu = [];  %Record various statistical indicators of each function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%------OOA algorithm------%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Run the OOA algorithm for "run" times
    for nrun=1:run
        J=nrun;
        [final]=OOA(J,fhd,max_iter,pop_size,variables_no,lower_bound,upper_bound,num);
        final_main(nrun)=final;
        Target_score(nrun)=final;
    end
    %% Record statistical indicators
    zz = [mean(final_main);std(final_main)];
    resu = [resu,zz];
    disp(['OOA: Mean:',num2str(zz(1)),' Std: ',num2str(zz(2))]);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% OOA
disp('OOA Results:')
    Sort_bestValue=sort(Target_score);
    BEST_Value=min(Target_score);
    mean_bestValue=mean(Target_score);
    std_bestValue=std(Target_score);
    var_bestValue=var(Target_score);
    median_bestValue=median(Target_score);
    range_bestValue=range(Target_score);
    disp(strcat('OOA for the ',num2str(num),' of CEC2017 function results: mean=',num2str(mean_bestValue),',std=',num2str(std_bestValue),',var=',num2str(var_bestValue),',median=', num2str(median_bestValue),',range=',num2str(range_bestValue)));
    disp(strcat('OOA for the ',num2str(num),' of CEC2017 function of the best results: Value_Best=',num2str(BEST_Value)));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%------Save------%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     RESULT = [RESULT;resu];   
end
if exist('result.xls','file')
    delete('result.xls')
end
%% Write the statistical results into the Excel table
A = "";
for i = 1:length(F)
    str = string(['F',num2str(F(i))]);
    A(2*(i-1)+1:2*i,1)= [str;str];
    A(2*(i-1)+1:2*i,2)= ["avg";"std"];
end
A = cellstr (A);
A = [A,num2cell(RESULT)];
title = {" "," ","OOA"};
A = [title;A];
xlswrite('result.xls', A)
rmpath(genpath(pwd))
