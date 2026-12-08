%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Discrete-time hybrid state space model of the dairy cow
%
% This hybrid model predicts methane production and milk production of the 
% average dairy cow in response to different feed intake. The system is
% described by a set of discrete-time equations with mode-dependent dynamics,
% suitable for simulating and analyzing cow's behavior.
% 
% If you use this model, please cite:
% Sadeghi et al., "From Herd-Level to Individualized Control: A Hybrid State-Space Model 
% for Feeding Individual Dairy Cows" (accepted in IFAC 2025). 
% DOI: 10.1016/j.ifacol.2025.11.783
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc
clear
close all

%% add path and library
addpath(genpath('bin'));

T_P = 5000;                                 % Simulation time
% constant diet for the simulation (Check the DefineSignals.m for time-variable inputs)
u = [9 35.6 17.2 17.6 11.2 1 3.7 1 3.7]'; 
% State-space model
[y, x] = cow_model(u, T_P);

%% plot the states and outputs
plotme