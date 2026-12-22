%__________________________________________________________________
%  Triangulation Topology Aggregation Optimizer
%  Developed in MATLAB R2018a
%
%  programmer: Shijie Zhao and Tianran Zhang   
%  E-mail: zhaoshijie@lntu.edu.cn
%          ztr20010118@126.com
%  The code is based on the following papers.
%  Shijie Zhao, Tianran Zhang, Liang Cai, Ronghua Yang. Triangulation
%  Topology Aggregation Optimizer: A novel mathematics-based meta-heuristic algorithm for engineering applications.
%  Expert Systems with Applications
%  DOI: 10.1016/j.eswa.2023.121744
%
%__________________________________________________________________
clear all 
clc
N=60; % Number of search agents
Max_iter=1000; % Maximum numbef of iterations
F_name='F2'; % Name of the test function
% Load details of the selected benchmark function
[lb,ub,dim,fobj]=Get_Functions_details(F_name);
tic;
[Bestfitness,Bestposition,Convergencecurve]=TTAO(N,Max_iter,lb,ub,dim,fobj);
Run_time=toc;
semilogy(1:Max_iter,Convergencecurve,'color','r','linewidth',2.5);
title('Convergence curve');
xlabel('Iteration');
ylabel('Best score obtained so far')
display(['The running time is:', num2str(Run_time)]);
display(['The best fitness is:', num2str(Bestfitness)]);
display(['The best position is: ', num2str(Bestposition)]);
