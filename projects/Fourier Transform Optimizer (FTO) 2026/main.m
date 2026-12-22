clear all
close all
clc
dbstop if error;
solutions_number = 30; % Number of Population
Func_name='F8';       % Name of the Test Function
max_iter = 500;       % Maximum number of iterations
% Load details of the selected benchmark function
[LB,UB,dim,fobj]=Get_Functions_details(Func_name);
[BestFitness,BestSolution,ConvergenceCurve] = FTO(solutions_number,max_iter,LB,UB,dim,fobj);   
%% Plots
figure('Position',[500 500 660 290])
% Draw Search Space
subplot(1,2,1);
func_plot(Func_name);
title('Parameter Space')
xlabel('X_1');
ylabel('X_2');
zlabel([Func_name,'( X_1 , X_2 )'])
% Draw Objective Space
subplot(1,2,2);
semilogy(ConvergenceCurve,'Color','r')
title('Objective Space')
xlabel('Iteration');
ylabel('Best Fitness');
axis tight
grid on
box on
legend('FTO')
display(['Best solution obtained by FTO is : ', num2str(BestSolution)]);
display(['Best fitness found by FTO is     : ', num2str(BestFitness)]);