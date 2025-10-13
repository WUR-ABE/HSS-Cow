function [p, ops, q] = DefineModelParameters

%% model parameters
p.miu = 0.018;                  % transfer from N to S (day)
p.landa_0 = 0.0017;             % Basal transfer from S to R (day)
p.landa_1 = 0.0063;             % X-dependant transfer from S to R (day)
p.gamma = 0.032;                % Pregnancy dependant transfer from S to R (day)
p.tau = 0.1;                    % Milking dependant transfer from S to R (day)
p.sigma = 0.0018;               % Transfer from R to A (day)
p.phi = 285;                    % Maximal pregnancy length (day)
p.alpha = 0.0111;               % Rate of decay of foetal growth rate
p.omega = 3.5e-6;               % Initial value of foetal growth (kg)

p.delta = 0.17;                 % Digestive contents:non-labile body mass (kg/kg)
p.X_M = 0.33;                   % Mature labile:non-labile body mass (kg/kg)
p.X_s = 0.20;                   % Safeguarded labile:non-labile body mass (kg/kg)
p.psi = 0.58;                   % Foetus:gravid uterus mass (kg/kg)
p.beta_X = 0.75;                % Fat:labile body mass (kg/kg)
p.beta_W = 0.03;                % Fat:non-labile body mass (kg/kg)

p.b_0 = 1.6;                    % Balancing (day)
p.m_0 = 0.03;                   % Mobilization (day)
p.k_0 = 1.1;                    % Digestive tract removal (day)

p.W_M = 500;                    % Mature non-labile body mass (kg)
p.nu_x = 1.1;                   % Labile body mass mobilization index parameter scaling individual
p.nu_y = 1.3;                   % Milk yield parameter scaling individual
p.nu_f = 1;                     % Milk fat secretion parameter scaling individual
p.nu_p = 1.1;                   % Milk protein secretion parameter scaling individual
p.nu_l = 1;                     % Milk lactose secretion parameter scaling individual
p.nu_h = 1;                     % Milk water secretion parameter scaling individual

p.P_x = 5.7;                    % Labile body mass balance ability
p.P_y = 5.0;                    % Milk secretion ability

p.y_fn = 1.26;                  % fat scaling exponent for milk constituent secretion ability
p.y_pn = 1.59;                  % protein scaling exponent for milk constituent secretion ability
p.y_ln = 1.13;                  % lactose scaling exponent for milk constituent secretion ability
p.y_hn = 1.15;                  % water scaling exponent for milk constituent secretion ability
p.y_fs = 0.97;                  % fat scaling exponent for milk constituent secretion ability
p.y_ps = 0.89;                  % protein scaling exponent for milk constituent secretion ability
p.y_ls = 1.27;                  % lactose scaling exponent for milk constituent secretion ability
p.y_hs = 1.21;                  % water scaling exponent for milk constituent secretion ability

p.k_fn = 0.0035;                % fat scaling coefficient of milk constituent secretion (kg/kg)
p.k_pn = 0.0030;                % protein scaling coefficient of milk constituent secretion (kg/kg)
p.k_ln = 0.0037;                % lactose scaling coefficient of milk constituent secretion (kg/kg)
p.k_hn = 0.0632;                % water scaling coefficient of milk constituent secretion (kg/kg)
p.k_fs = 0.0032;                % fat scaling coefficient of milk constituent secretion (kg/kg)
p.k_ps = 0.0027;                % protein scaling coefficient of milk constituent secretion (kg/kg)
p.k_ls = 0.0049;                % lactose scaling coefficient of milk constituent secretion (kg/kg)
p.k_hs = 0.0848;                % water scaling coefficient of milk constituent secretion (kg/kg)

p.e_U = 29.299;                 % Pregnancy requirement (MJ/kg)
p.e_M = 0.599;                  % Maintenance requirement (MJ/kg^0.75)
p.e_F = 59.814;                 % Milk fat secretion requirement (MJ/kg)
p.e_P = 32.287;                 % Milk protein secretion requirement (MJ/kg)
p.e_L = 25.799;                 % Milk lactose secretion requirement (MJ/kg)
p.e_H = 0.603;                  % Milk water secretion requirement (MJ/kg)

p.theta_P = 5;                  % scaling parameter
p.theta_Y = 5;                  % scaling parameter
p.theta_AW = 5;                 % scaling parameter

p.X_p = 0.16;                   % level of protection of the pregnancy function
p.X_AW = 0.1;                   % level of body reserve at which energy deficit starts
p.X_Y = 0.22;                   % body reserves recovery prevails over milk yield
p.X_l = 0.3;                    % threshold of labile to non-labile body mass ratio

p.EBW_B = 0.197*(p.W_M*(1 + p.X_M))^0.83; % empty body weight at birth
p.W_B = 0.97*p.EBW_B;           % Non labile body mass weight at birth (kg)
p.epsilon = p.omega/p.W_B;      
p.Z = p.epsilon*exp(-log(p.epsilon)/(1-exp(-p.alpha*p.phi)));
p.PCI = 83;                    % Parturition to conception interval

%% 
ops.nr = 0;       % #references
ops.ny = 5;       % #measurements
ops.nx = 11;      % #states
ops.nu = 9;       % #control signals
ops.nd = 0;       % #disturbances

%%
q.s = 450;
q.q1 = 0;
q.q2 = 0;
q.q3 = 0;
q.c1 = 0;
q.c2 = 0;

end