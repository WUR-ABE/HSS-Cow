%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Discrete-time hybrid state space model of the dairy cow
%
% This hybrid model predicts methane production and milk production of the 
% average dairy cow in response to different feed intake. The system is
% described by a set of discrete-time equations with mode-dependent dynamics,
% suitable for simulating and analyzing cow's behavior.
% 
% If you use this model, please cite:
% Sadeghi et al., "From Herd-Level to Individualized Control: A Hybrid State-Space 
% Model for Feeding Individual Dairy Cows" (accepted in IFAC 2025). 
% DOI: 10.1016/j.ifacol.2025.11.783
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [y, x] = cow_model(input, T_P)

% model parameters
[p, ops, b] = DefineModelParameters();

% simulation parameters
ops.N = T_P;                     % #samples in simulation
ops.ts = 1;                       % sample period
ops.t = 0:ops.ts:ops.N*ops.ts;    % time

% signals
[y, x, u] = DefineSignals(ops, input);

% time-loop
mode = 1;
for k = 2:ops.N
    switch mode
        case 1 % calf
            % propagate system one time step ahead
            x(:, k+1) = f1(x(:, k), u(:, k), p);
            y(:, k)   = g1(x(:, k), u(:, k), p);
        case 2 % pregnant
            x(:, k+1) = f2(x(:, k), u(:, k), p);
            y(:, k)   = g2(x(:, k), u(:, k), p);
            b.c2 = b.c2 + 1; % pregnancy clock
        case 3 % lactating
            x(:, k+1) = f3(x(:, k), u(:, k), p);
            y(:, k)   = g3(x(:, k), u(:, k), p);
            b.c1 = b.c1 + 1; % milking clock
        case 4 % pregnant and lactating
            x(:, k+1) = f4(x(:, k), u(:, k), p);
            y(:, k)   = g4(x(:, k), u(:, k), p);
            b.c1 = b.c1 + 1; % milking clock
            b.c2 = b.c2 + 1; % pregnancy clock
    end
    %% Guards and Resets
    % Conception
    if mode == 1 && k == b.s
        x(7, k+1) = x(7, k) + p.epsilon;
        x(6, k+1) = x(6, k) + 1e-3;
        x(10, k+1) = x(10, k) - p.epsilon - 1e-3;
        mode = 2;
        b.c2 = 1;
    end

    % Parturition
    if x(7, k+1) >= 1-(x(5, k+1)+x(6, k+1))-p.epsilon
        b.q3 = b.q3 + 1;
        b.s = k + 1 + p.PCI;
        Delta_x7 = x(7, k+1) - x(7, k);
        x(7, k+1) = 0;
        x(8, k+1) = x(8, k) + x(7, k);
        x(2, k+1) = 0;
        x(10, k+1) = x(10, k+1) + Delta_x7;
        b.c2 = 0;
        mode = 3;
    end

    % prevent from unrealistic start of reprodctive cycles in old animals
    if mode == 3 && k == b.s && x(6, k+1) < 0.2
        x(7, k+1) = x(7, k) + p.epsilon;
        x(10, k+1) = x(10, k) - p.epsilon;
        mode = 4;
    end

    % Cow is old and infertile
    if x(6, k+1) > 0.2 && b.c1 >= 320 && mode == 3
        disp('The cow is old')
        disp('Age (day):')
        disp(k)
        break
    end

    % drying off
    if b.c1 >= 320 && mode == 4
        b.c1 = 0;
        mode = 2;
    end

end
end

