%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Discrete-time hybrid state space model of the dairy cow
%
% This hybrid model predicts methane production and milk production of the average dairy cow
% in response to different feed intake. The system is described by a set of discrete-time
% equations with mode-dependent dynamics, suitable for simulating and analyzing cow behavior
% 
% If you use this model, please cite:
% Sadeghi et al., "From Herd-Level to Individualized Control: A Hybrid State-Space Model 
% for Feeding Individual Dairy Cows" (accepted in IFAC 2025). 
% DOI will be added when available.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


clc
clear
close all

%% Initial states
X_0 = [42.6969; 0; 1.3281; 12.2168; 0.4594; 0; 0; 0; 0; 0.5406; 2.2796; 0; 0; 0; 0; 450]; % Initial states
T_P = 5000; % prediction horizon
t = 2;
dt = 1;
n = t;
u = [9 35.6 18.2 18.6 11.2 3.7 3.7]/100; % diet (kg DM/ kg DM)

%% Initial states
% Continuous states
x_1(n) = X_0(1); % Non-labile body mass
x_2(n) = X_0(2); % Gravid uterus weight
x_3(n) = X_0(3); % Labile body mass
x_4(n) = X_0(4); % Digestive tract contents weight
x_5(n) = X_0(5); % Growth priority
x_6(n) = X_0(6); % Aging priority
x_7(n) = X_0(7); % Unborn priority
x_8(n) = X_0(8); % Newborn priority
x_9(n) = X_0(9); % Suckling priority
x_10(n) = X_0(10); % Reserve priority

% Discrete States
q_1 = X_0(12); % milking
q_2 = X_0(13); % pregnant
q_3 = X_0(14); % reproductive cycle

% Clock
c_1(n) = X_0(15); % day in milking

% Switch Conditions
s_1 = X_0(16); % age at conception (day)

%% feed characteristics
% from CVB
NDF = [494; 539; 352; 128; 119;  313; 135]/1000;
EE =  [38; 36; 33; 43; 17; 8; 17]/1000;
DM = [165; 450; 398; 863; 877; 912; 867]/1000;
DOM = [740; 704; 724; 882; 843; 796; 877]/1000;

%% Initial parameters
miu = 0.06; % transfer from N to S (day)
landa_0 = 0.0017; % Basal transfer from S to R (day)
landa_1 = 0.0063; % X-dependant transfer from S to R (day)
gamma = 0.032; % Pregnancy dependant transfer from S to R (day)
tau = 0.1; % Milking dependant transfer from S to R (day)
sigma = 0.0018; % Transfer from R to A (day)
phi = 285; % Maximal pregnancy length (day)
alpha = 0.0111; % Rate of decay of foetal growth rate
omega = 3.5e-6; % Initial value of foetal growth (kg)

delta = 0.17; % Digestive contents:non-labile body mass (kg/kg)
X_M = 0.33; % Mature labile:non-labile body mass (kg/kg)
X_s = 0.20; % Safeguarded labile:non-labile body mass (kg/kg)
psi = 0.58; % Foetus:gravid uterus mass (kg/kg)
beta_X = 0.75; % Fat:labile body mass (kg/kg)
beta_W = 0.03; % Fat:non-labile body mass (kg/kg)

b_0 = 1.6; % Balancing (day)
m_0 = 0.03; % Mobilization (day)
k_0 = 1.1; % Digestive tract removal (day)

% inputs
W_M = 500; % Mature non-labile body mass (kg)
nu_x = 1;
nu_y = 1;
nu_f = 1;
nu_p = 1;
nu_l = 1;
nu_h = 1;

P_x = 5.7; % Labile body mass balance ability
P_y = 5.0; % Milk secretion ability

% scaling exponent for milk constituent secretion ability 
y_fn = 1.26; % fat
y_pn = 1.59; % protein
y_ln = 1.13; % lactose
y_hn = 1.15; % water
y_fs = 0.97; % fat
y_ps = 0.89; % protein
y_ls = 1.27; % lactose
y_hs = 1.21; % water

% Scaling coefficient of milk constituent secretion (kg/kg) 
k_fn = 0.0035; % fat
k_pn = 0.0030; % protein
k_ln = 0.0037; % lactose
k_hn = 0.0632; % water
k_fs = 0.0032; % fat
k_ps = 0.0027; % protein
k_ls = 0.0049; % lactose
k_hs = 0.0848; % water

% feed intake characteristic
den = 0;
num = 0;
for h = 1:length(u)
    num = num + u(h)*DOM(h);
    den = den + u(h);
end
e_D = 4.1855*(4.29*num/den - 0.31); % Dietary ME content (DM basis) (MJ/kg)
e_D_Ref = 11.297; % Reference Dietary content
DMC = sum(u)/sum(u./DM'); % Dry matter content

e_U = 29.299; % Pregnancy requirement (MJ/kg)
e_M = 0.599; % Maintenance requirement (MJ/kg^0.75)
e_F = 59.814; % Milk fat secretion requirement (MJ/kg)
e_P = 32.287; % Milk protein secretion requirement (MJ/kg)
e_L = 25.799; % Milk lactose secretion requirement (MJ/kg)
e_H = 0.603; % Milk water secretion requirement (MJ/kg)
EBW_B = 0.197*(W_M*(1 + X_M))^0.83; % empty body weight at birth
W_B = 0.97*EBW_B; % Non labile body mass weight at birth (kg)
x_5(1) = 1 - (W_B/W_M)^(1/4);

% Parameters (thresholds)
theta_P = 5;
theta_Y = 5;
theta_AW = 5;
X_p = 0.16; % level of protection o the pregnancy function
X_AW = 0.1; % level of body reserve at which energy deficit starts
X_Y = 0.22; % body reserves recovery prevails over milk yield
X_l = 0.3; % threshold of labile to non-labile body mass ratio
U_X_F = 1;
U_X_P = 0;
U_X_H = 0;
U_X_L = 0;

epsilon = omega/W_B;
Z = epsilon*exp(-log(epsilon)/(1-exp(-alpha*phi)));
PCI = 83;
e_Xa = (39.748*beta_X + 3.75*23.849*0.22*(1 - beta_X))/0.75; % metabolizable energy requirement for the storage of 1 kg X
e_Xc = (39.748*beta_X + 23.849*0.22*(1 - beta_X))*0.82; % metabolizable energy supply by the mobilization of 1kg X

%% mode initialization
if n < 450
    mode = 1; % calf
    Delta_x7 = 0;
elseif q_1 == 0 && q_2 == 1
    mode = 2; % pregnant
    Delta_x7 = alpha*log(Z/x_7(n))*x_7(n);
elseif q_1 == 1 && q_2 == 0
    mode = 3; % lactation
    Delta_x7 = 0;
elseif q_1 == 1 && q_2 == 1
    mode = 4; % lactation and pregnant
    Delta_x7 = alpha*log(Z/x_7(n))*x_7(n);
end
y_1 = zeros(1, T_P);
y_2 = zeros(1, T_P);
y_3 = zeros(1, T_P);
y_4 = zeros(1, T_P);
y_5 = zeros(1, T_P);

for n = t:t+T_P
    switch mode
        case 1 % calf
            M_Ref = e_M*(x_1(n) + x_3(n) + x_2(n) + x_4(n))^0.75; % Maintenance energy requirement
            % Change in Labile body mass
            dX_Ref = (1 - x_5(n))^P_x*(b_0*(1 - (x_3(n)/W_M)/X_M)*x_10(n) - m_0*x_8(n)*x_3(n)*nu_x);

            % dx = reference balance of labile body mass - reference mobilization of labile body mass
            A_X_Ref = e_Xa*dX_Ref*smooth(dX_Ref);
            C_X_Ref = -e_Xc*dX_Ref*smooth(-dX_Ref);

            dGU_Ref = Delta_x7*W_B/psi; % change rate of Gravid uterus weight
            P_Ref = e_U*(dGU_Ref); % Pregnancy energy requirement

            % Milk production
            Y_Ref = 0;

            % energy requirements
            I_Ref = (M_Ref + Y_Ref + P_Ref + A_X_Ref - C_X_Ref)/...
                (1 - x_5(n)*(x_5(n) + x_6(n) + x_10(n)));
            A_W_Ref = x_5(n)*(x_5(n) + x_6(n) + x_10(n))*I_Ref; % Energy for non-labile mass growth

            X_L = x_3(n)/x_1(n); % Labile to non-labile body mass ratio
            DMI_Ref = I_Ref/e_D; % Dry matter intake reference
            DMIC = (e_D/e_D_Ref)*I_Ref/e_D_Ref; % DMI capacity
            q = 1/(1 + (X_L/X_l)^5);

            EBF = beta_W*x_1(n)*x_1(n)/W_M + beta_X*x_3(n); % empty body fat content (kg)

            prot_w = 0.22*(1 - beta_W*(x_1(n)/W_M)); % protein contents of body compartments W
            e_W = (39.748*beta_W*(x_1(n)/W_M) + 3.75*23.849*prot_w)/0.75; % metabolizable energy requirement for the storage of 1 kg W

            % regulating sub model
            I = e_D*(DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref))); % Actual metabolizable energy intake
            delta_I = I - I_Ref; % differences between actual ME intake and reference cow (one objective)
            f = I/I_Ref;
            Psi = 1/(1 + f^20);

            % Partitioning function for energy flows (Y: milk, P: Pregnancy, AW:
            % Growth, M: maintenace, CX & AX: body fat)
            Theta_AW = x_5(n)*(1 - Psi) - ...
                (x_5(n)*(1 - Psi) - x_5(n)/x_5(1)*(1 - Psi) - A_W_Ref/I_Ref*Psi)/(1 + (X_L/X_AW)^theta_AW);
            Theta_X = 1 - (Theta_AW);
            delta_BX = delta_I*Theta_X;
            delta_AX = -A_X_Ref*smooth(-A_X_Ref - delta_BX + C_X_Ref) + ...
                (delta_BX - C_X_Ref)*smooth(delta_BX - C_X_Ref + A_X_Ref);
            delta_CX = (-delta_BX - A_X_Ref)*smooth(-delta_BX - A_X_Ref + C_X_Ref) + ...
                -C_X_Ref*smooth(-C_X_Ref + delta_BX + A_X_Ref);
            delta_AW = Theta_AW*delta_I;

            A_W = A_W_Ref + delta_AW; % Actual non labile mass growth allocation energy
            A_X = A_X_Ref + delta_AX; % Actual non labile mass anabolism
            C_X = C_X_Ref + delta_CX; % Actual non labile mass catabolism

            % body weight
            Delta_x1 = A_W/e_W;
            Delta_x2 = 0;
            Delta_x3 = A_X/e_Xa - C_X/e_Xc;      
            Delta_x4 = (DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)))/ ...
                DMC - k_0*(x_4(n) - delta*x_1(n));
            % priority states
            Delta_x5 = -((4*W_M^(1/4)*(x_1(n) + Delta_x1)^(3/4))^(-1))*Delta_x1;
            Delta_x6 = 0;
            Delta_x7 = 0;
            Delta_x8 = 0;
            Delta_x9 = 0;
            Delta_x10 = - Delta_x5 - Delta_x6 - Delta_x7 - Delta_x8 - Delta_x9;

            x_1(n+1) = x_1(n) + Delta_x1; % Non-labile body mass (kg)
            x_2(n+1) = x_2(n) + Delta_x2; % Gravid uterus mass (kg)
            x_3(n+1) = x_3(n) + Delta_x3; % Labile body mass (kg)
            x_4(n+1) = x_4(n) + Delta_x4; % Digestive tract contents mass (kg)
            x_5(n+1) = x_5(n) + Delta_x5; % Growth priority
            x_6(n+1) = x_6(n) + Delta_x6; % Aging priority
            x_7(n+1) = x_7(n) + Delta_x7; % Unborn priority
            x_8(n+1) = x_8(n) + Delta_x8; % Newborn priority
            x_9(n+1) = x_9(n) + Delta_x9; % Suckling priority
            x_10(n+1) = x_10(n) + Delta_x10; % Reserves priority
            
            % Outputs
            y_1(n) = DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)); % DMI (kg)
            y_2(n) = x_1(n) + x_3(n) + x_2(n) + x_4(n); % Body weight (kg)
            y_3(n) = (EBF/(1 - exp(-0.0068*(x_1(n) + x_3(n) - EBF)))^3.7235 - 17.9)/39.8; % body condition score (1-5 scale)
            y_4(n) = 0; % Milk (kg)
            y_5(n) = y_1(n)*(14 - 0.375*u*EE + 0.224*u*NDF); % methane (g)

            % Days in milk clock
            c_1(n+1) = 0;

        case 2 % pregnancy

            M_Ref = e_M*(x_1(n) + x_3(n) + x_2(n) + x_4(n))^0.75; % Maintenance energy requirement
            % Change in Labile body mass
            dX_Ref = (1 - x_5(n))^P_x*(b_0*(1 - (x_3(n)/W_M)/X_M)*x_10(n) - m_0*x_8(n)*x_3(n)*nu_x);

            % dx = reference balance of labile body mass - reference mobilization of labile body mass
            A_X_Ref = e_Xa*dX_Ref*smooth(dX_Ref);
            C_X_Ref = -e_Xc*dX_Ref*smooth(-dX_Ref);

            dGU_Ref = Delta_x7*W_B/psi; % change rate of Gravid uterus weight
            P_Ref  = e_U*(dGU_Ref); % Pregnancy energy requirement
            % energy requirement
            I_Ref = (M_Ref + P_Ref + A_X_Ref - C_X_Ref)/...
                (1 - x_5(n)*(x_5(n) + x_6(n) + x_10(n)));
            A_W_Ref = x_5(n)*(x_5(n) + x_6(n) + x_10(n))*I_Ref; % Energy for non-labile mass growth

            X_L = x_3(n)/x_1(n); % Labile to non-labile body mass ratio
            DMI_Ref = I_Ref/e_D; % Dry matter intake reference
            DMIC = (e_D/e_D_Ref)*I_Ref/e_D_Ref;
            q = 1/(1 + (X_L/X_l)^5);
            EBF = beta_W*x_1(n)*x_1(n)/W_M + beta_X*x_3(n); % empty body fat content (kg)

            prot_w = 0.22*(1 - beta_W*(x_1(n)/W_M)); % protein contents of body compartments W
            e_W = (39.748*beta_W*(x_1(n)/W_M) + 3.75*23.849*prot_w)/0.75; % metabolizable energy requirement for the storage of 1 kg W
            
            % regulating sub model
            I = e_D*(DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref))); % Actual metabolizable energy intake
            delta_I = I - I_Ref; % differences between actual ME intake and reference cow
            f = I/I_Ref;
            Psi = 1/(1 + f^20);

            % Partitioning function for energy flows (Y: milk, P: Pregnancy, AW:
            % Growth, M: maintenace, CX & AX: body fat)
            Theta_Y = x_9(n)*(1 - Psi) - (x_9(n)*(1 - Psi) - Y_Ref/I_Ref*Psi)/(1 + (X_L/X_Y)^theta_Y);
            Theta_P = (P_Ref/I_Ref*Psi)/(1 + (X_L/X_p)^theta_P);
            Theta_AW = x_5(n)*(1 - Psi) - ...
                (x_5(n)*(1 - Psi) - x_5(n)/x_5(1)*(1 - Psi) - A_W_Ref/I_Ref*Psi)/(1 + (X_L/X_AW)^theta_AW);
            Theta_M = 0;
            Theta_X = 1 - (Theta_Y + Theta_P + Theta_M + Theta_AW);
            delta_BX = delta_I*Theta_X;
            delta_AX = -A_X_Ref*smooth(-A_X_Ref - delta_BX + C_X_Ref) + ...
                (delta_BX - C_X_Ref)*smooth(delta_BX - C_X_Ref + A_X_Ref);
            delta_CX = (-delta_BX - A_X_Ref)*smooth(-delta_BX - A_X_Ref + C_X_Ref) + ...
                -C_X_Ref*smooth(-C_X_Ref + delta_BX + A_X_Ref);
            delta_AW = Theta_AW*delta_I;
            delta_P = delta_I*Theta_P;
            P = P_Ref + delta_P; % Actual pregnancy allocation energy
            A_W = A_W_Ref + delta_AW; % Actual non labile mass growth allocation energy
            A_X = A_X_Ref + delta_AX; % Actual non labile mass anabolism
            C_X = C_X_Ref + delta_CX; % Actual non labile mass catabolism

            % metabolic states (body mass)
            Delta_x1 = A_W/e_W;
            Delta_x2 = P/e_U;
            Delta_x3 = A_X/e_Xa - C_X/e_Xc;
            Delta_x4 = (DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)))/ ...
                DMC - k_0*(x_4(n) - delta*x_1(n));
            % priority states
            Delta_x5 = -((4*W_M^(1/4)*(x_1(n) + Delta_x1)^(3/4))^(-1))*Delta_x1;
            Delta_x6 = sigma*x_6(n)*(1 - x_6(n));
            Delta_x7 = alpha*log(Z/x_7(n))*x_7(n);
            Delta_x8 = 0;
            Delta_x9 = -(landa_0 + landa_1/(1 + ...
                (((x_3(n) + Delta_x3)/(x_1(n) + Delta_x1))/X_s)^5) + gamma*x_7(n) + tau)*x_9(n);
            Delta_x10 = - Delta_x5 - Delta_x6 - Delta_x7 - Delta_x8 - Delta_x9;

            x_1(n+1) = x_1(n) + Delta_x1; % Non-labile body mass (kg)
            x_2(n+1) = x_2(n) + Delta_x2; % Gravid uterus mass (kg)
            x_3(n+1) = x_3(n) + Delta_x3; % Labile body mass (kg)
            x_4(n+1) = x_4(n) + Delta_x4; % Digestive tract contents mass (kg)
            x_5(n+1) = x_5(n) + Delta_x5; % Growth priority
            x_6(n+1) = x_6(n) + Delta_x6; % Aging priority
            x_7(n+1) = x_7(n) + Delta_x7; % Unborn priority
            x_8(n+1) = x_8(n) + Delta_x8; % Newborn priority
            x_9(n+1) = x_9(n) + Delta_x9; % Suckling priority
            x_10(n+1) = x_10(n) + Delta_x10; % Reserves priority

            % Outputs
            y_1(n) = DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)); % DMI (kg)
            y_2(n) = x_1(n) + x_3(n) + x_2(n) + x_4(n); % Body mass (kg)
            y_3(n) = (EBF/(1 - exp(-0.0068*(x_1(n) + x_3(n) - EBF)))^3.7235 - 17.9)/39.8; % Body condition score (1-5)
            y_4(n) = 0; % Milk (kg)
            y_5(n) = y_1(n)*(14 - 0.375*u*EE + 0.224*u*NDF); % Methane (g)

            % Days in milk clock
            c_1(n+1) = 0;

        case 3 % lactation
            M_Ref = e_M*(x_1(n) + x_3(n) + x_2(n) + x_4(n))^0.75; % Maintenance energy requirement
            % Change in Labile body mass
            dX_Ref = (1 - x_5(n))^P_x*(b_0*(1 - (x_3(n)/W_M)/X_M)*x_10(n) - m_0*x_8(n)*x_3(n)*nu_x);

            % dx = reference balance of labile body mass - reference mobilization of labile body mass
            A_X_Ref = e_Xa*dX_Ref*smooth(dX_Ref);
            C_X_Ref = -e_Xc*dX_Ref*smooth(-dX_Ref);

            dGU_Ref = 0; % change rate of Gravid uterus weight
            P_Ref  = e_U*(dGU_Ref); % Pregnancy energy requirement

            % Milk production
            % daily yield of milk constituent: Fat, protein, water, lactose
            MY_F_Ref = (1 - x_5(n))^P_y*(k_fn*x_8(n)^y_fn + k_fs*x_9(n)^y_fs)*W_M*nu_y*nu_f;
            MY_P_Ref = (1 - x_5(n))^P_y*(k_pn*x_8(n)^y_pn + k_ps*x_9(n)^y_ps)*W_M*nu_y*nu_p;
            MY_H_Ref = (1 - x_5(n))^P_y*(k_hn*x_8(n)^y_hn + k_hs*x_9(n)^y_hs)*W_M*nu_y*nu_h;
            MY_L_Ref = (1 - x_5(n))^P_y*(k_ln*x_8(n)^y_ln + k_ls*x_9(n)^y_ls)*W_M*nu_y*nu_l;
            
            % Milk energy requirement
            Y_Ref = e_F*MY_F_Ref + e_P*MY_P_Ref + e_H*MY_H_Ref + e_L*MY_L_Ref;
            Y_F_Ref = e_F*MY_F_Ref; % energy requirement for fat yield
            Y_P_Ref = e_P*MY_P_Ref; % energy requirement for protein yield
            Y_H_Ref = e_H*MY_H_Ref; % energy requirement for water yield
            Y_L_Ref = e_L*MY_L_Ref; % energy requirement for lactose yield

            % energy requirement
            I_Ref = (M_Ref + Y_Ref + P_Ref + A_X_Ref - C_X_Ref)/...
                (1 - x_5(n)*(x_5(n) + x_6(n) + x_10(n)));
            A_W_Ref = x_5(n)*(x_5(n) + x_6(n) + x_10(n))*I_Ref; % Energy for non-labile mass growth

            X_L = x_3(n)/x_1(n); % Labile to non-labile body mass ratio
            DMI_Ref = I_Ref/e_D; % Dry matter intake reference
            DMIC = (e_D/e_D_Ref)*I_Ref/e_D_Ref; % Dry matter capacity
            q = 1/(1 + (X_L/X_l)^5);
            EBF = beta_W*x_1(n)*x_1(n)/W_M + beta_X*x_3(n); % empty body fat content (kg)

            prot_w = 0.22*(1 - beta_W*(x_1(n-1)/W_M)); % protein contents of body compartments W
            e_W = (39.748*beta_W*(x_1(n-1)/W_M) + 3.75*23.849*prot_w)/0.75; % metabolizable energy requirement for the storage of 1 kg W
            
            % regulating sub model (allocation in Puillet)
            I = e_D*(DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref))); % Actual metabolizable energy intake
            delta_I = I - I_Ref; % differences between actual ME intake and reference cow
            f = I/I_Ref;
            Psi = 1/(1 + f^20);

            % Partitioning function for energy flows (Y: milk, P: Pregnancy, AW:
            % Growth, M: maintenace, CX & AX: body fat)
            Theta_Y = x_9(n)*(1 - Psi) - ...
                (x_9(n)*(1 - Psi) - Y_Ref/I_Ref*Psi)/(1 + (X_L/X_Y)^theta_Y);
            Theta_P = (P_Ref/I_Ref*Psi)/(1 + (X_L/X_p)^theta_P);
            Theta_AW = x_5(n)*(1 - Psi) - (x_5(n)*(1 - Psi) - ...
                x_5(n)/x_5(1)*(1 - Psi) - A_W_Ref/I_Ref*Psi)/(1 + (X_L/X_AW)^theta_AW);
            Theta_M = 0;
            Theta_X = 1 - (Theta_Y + Theta_P + Theta_M + Theta_AW);
            delta_BX = delta_I*Theta_X;
            delta_AX = -A_X_Ref*smooth(-A_X_Ref - delta_BX + C_X_Ref) + ...
                (delta_BX - C_X_Ref)*smooth(delta_BX - C_X_Ref + A_X_Ref);
            delta_CX = (-delta_BX - A_X_Ref)*smooth(-delta_BX - A_X_Ref + C_X_Ref) + ...
                -C_X_Ref*smooth(-C_X_Ref + delta_BX + A_X_Ref);
            delta_AW = Theta_AW*delta_I;
            delta_M =  delta_I*Theta_M;
            delta_P = delta_I*Theta_P;
            delta_Y_D = (delta_I - delta_M - delta_P - delta_AW - delta_AX);
            delta_Y_X = delta_CX;
            A_W = A_W_Ref + delta_AW; % Actual non labile mass growth allocation energy
            A_X = A_X_Ref + delta_AX; % Actual non labile mass anabolism
            C_X = C_X_Ref + delta_CX; % Actual non labile mass catabolism

            U_D_F = Y_F_Ref/Y_Ref;
            U_D_P = Y_P_Ref/Y_Ref;
            U_D_H = Y_H_Ref/Y_Ref;
            U_D_L = Y_L_Ref/Y_Ref;
            Y_P = Y_P_Ref + U_D_P*delta_Y_D;
            Y_H = Y_H_Ref + U_D_H*delta_Y_D;
            Y_L = Y_L_Ref + U_D_L*delta_Y_D;
                       
            % Metabolic states (Body mass)
            Delta_x1 = A_W/e_W;
            Delta_x2 = 0;
            Delta_x3 = A_X/e_Xa - C_X/e_Xc;
            Delta_x4 = (DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)))/ ...
                DMC - k_0*(x_4(n) - delta*x_1(n));
            % Priority states
            Delta_x5 = -((4*W_M^(1/4)*(x_1(n) + Delta_x1)^(3/4))^(-1))*Delta_x1;
            Delta_x6 = sigma*x_6(n)*(1 - x_6(n));
            Delta_x7 = 0;
            Delta_x8 = -miu*x_8(n);
            Delta_x9 = miu*x_8(n) - (landa_0 + landa_1/(1 + ...
                (((x_3(n) + Delta_x3)/(x_1(n) + Delta_x1))/X_s)^5) + gamma*x_7(n))*x_9(n);
            Delta_x10 = - Delta_x5 - Delta_x6 - Delta_x7 - Delta_x8 - Delta_x9;

            x_1(n+1) = x_1(n) + Delta_x1; % Non-labile body mass (kg)
            x_2(n+1) = x_2(n) + Delta_x2; % Gravid uterus mass (kg)
            x_3(n+1) = x_3(n) + Delta_x3; % Labile body mass (kg)
            x_4(n+1) = x_4(n) + Delta_x4; % Digestive tract contents mass (kg)
            x_5(n+1) = x_5(n) + Delta_x5; % Growth priority
            x_6(n+1) = x_6(n) + Delta_x6; % Aging priority
            x_7(n+1) = x_7(n) + Delta_x7; % Unborn priority
            x_8(n+1) = x_8(n) + Delta_x8; % Newborn priority
            x_9(n+1) = x_9(n) + Delta_x9; % Suckling priority
            x_10(n+1) = x_10(n) + Delta_x10; % Reserves priority

            % Outputs
            y_1(n) = DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)); % DMI (kg)
            y_2(n) = x_1(n) + x_3(n) + x_2(n) + x_4(n); % Body mass (kg)
            y_3(n) = (EBF/(1 - exp(-0.0068*(x_1(n) + x_3(n) - EBF)))^3.7235 - 17.9)/39.8; % body condition score (1-5 scale)
            y_4(n) = ((Y_F_Ref + U_D_F*delta_Y_D)/e_F + delta_Y_X/(0.75*e_F)) + ... 
                Y_P/e_P + Y_H/e_H + Y_L/e_L; % Milk production (kg)
            y_5(n) = y_1(n)*(14 - 0.375*u*EE + 0.224*u*NDF); % methane (g)
            
            % Days in milk clock
            c_1(n+1) = c_1(n) + 1;

        case 4 % pregnant and lactating
            M_Ref = e_M*(x_1(n) + x_3(n) + x_2(n) + x_4(n))^0.75; % Maintenance energy requirement
            % Change in Labile body mass
            dX_Ref = (1 - x_5(n))^P_x*(b_0*(1 - (x_3(n)/W_M)/X_M)*x_10(n) - m_0*x_8(n)*x_3(n)*nu_x);

            % dx = reference balance of labile body mass - reference mobilization of labile body mass
            A_X_Ref = e_Xa*dX_Ref*smooth(dX_Ref);
            C_X_Ref = -e_Xc*dX_Ref*smooth(-dX_Ref);

            dGU_Ref = Delta_x7*W_B/psi; % change rate of Gravid uterus weight
            P_Ref  = e_U*(dGU_Ref); % Pregnancy energy requirement

            % Milk production
            % daily yield of milk constituent: Fat, protein, water, lactose
            MY_F_Ref = (1 - x_5(n))^P_y*(k_fn*x_8(n)^y_fn + k_fs*x_9(n)^y_fs)*W_M*nu_y*nu_f;
            MY_P_Ref = (1 - x_5(n))^P_y*(k_pn*x_8(n)^y_pn + k_ps*x_9(n)^y_ps)*W_M*nu_y*nu_p;
            MY_H_Ref = (1 - x_5(n))^P_y*(k_hn*x_8(n)^y_hn + k_hs*x_9(n)^y_hs)*W_M*nu_y*nu_h;
            MY_L_Ref = (1 - x_5(n))^P_y*(k_ln*x_8(n)^y_ln + k_ls*x_9(n)^y_ls)*W_M*nu_y*nu_l;
           
            % Milk energy requirement
            Y_Ref = e_F*MY_F_Ref + e_P*MY_P_Ref + e_H*MY_H_Ref + e_L*MY_L_Ref;
            Y_F_Ref = e_F*MY_F_Ref; % energy requirement for fat yield
            Y_P_Ref = e_P*MY_P_Ref; % energy requirement for protein yield
            Y_H_Ref = e_H*MY_H_Ref; % energy requirement for water yield
            Y_L_Ref = e_L*MY_L_Ref; % energy requirement for lactose yield

            % energy requirements
            I_Ref = (M_Ref + Y_Ref + P_Ref + A_X_Ref - C_X_Ref)/...
                (1 - x_5(n)*(x_5(n) + x_6(n) + x_10(n)));
            A_W_Ref = x_5(n)*(x_5(n) + x_6(n) + x_10(n))*I_Ref; % Energy for non-labile mass growth

            X_L = x_3(n)/x_1(n); % Labile to non-labile body mass ratio
            DMI_Ref = I_Ref/e_D; % Dry matter intake reference
            DMIC = (e_D/e_D_Ref)*I_Ref/e_D_Ref;
            q = 1/(1 + (X_L/X_l)^5);
            EBF = beta_W*x_1(n)*x_1(n)/W_M + beta_X*x_3(n); % empty body fat content (kg)
            
            prot_w = 0.22*(1 - beta_W*(x_1(n)/W_M)); % protein contents of body compartments W
            e_W = (39.748*beta_W*(x_1(n)/W_M) + 3.75*23.849*prot_w)/0.75; % metabolizable energy requirement for the storage of 1 kg W
            
            % regulating sub model (allocation in Puillet)
            I = e_D*(DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref))); % Actual metabolizable energy intake
            delta_I = I - I_Ref; % differences between actual ME intake and reference cow
            f = I/I_Ref;
            Psi = 1/(1 + f^20);

            % Partitioning function for energy flows (Y: milk, P: Pregnancy, AW:
            % Growth, M: maintenace, CX & AX: body fat)
            Theta_Y = x_9(n)*(1 - Psi) - ...
                (x_9(n)*(1 - Psi) - Y_Ref/I_Ref*Psi)/(1 + (X_L/X_Y)^theta_Y);
            Theta_P = (P_Ref/I_Ref*Psi)/(1 + (X_L/X_p)^theta_P);
            Theta_AW = x_5(n)*(1 - Psi) - (x_5(n)*(1 - Psi) - ...
                x_5(n)/x_5(1)*(1 - Psi) - A_W_Ref/I_Ref*Psi)/(1 + (X_L/X_AW)^theta_AW);
            
            delta_BX = delta_I*(1 - (Theta_Y + Theta_P + Theta_AW));
            delta_AX = -A_X_Ref*smooth(-A_X_Ref - delta_BX + C_X_Ref) + ...
                (delta_BX - C_X_Ref)*smooth(delta_BX - C_X_Ref + A_X_Ref);
            delta_CX = (-delta_BX - A_X_Ref)*smooth(-delta_BX - A_X_Ref + C_X_Ref) + ...
                -C_X_Ref*smooth(-C_X_Ref + delta_BX + A_X_Ref);
            delta_AW = Theta_AW*delta_I;
            delta_M =  0;
            delta_P = delta_I*Theta_P;
            delta_Y_D = (delta_I - delta_M - delta_P - delta_AW - delta_AX);
            delta_Y_X = delta_CX;
            P = P_Ref + delta_P; % Actual pregnancy allocation energy
            A_W = A_W_Ref + delta_AW; % Actual non labile mass growth allocation energy
            A_X = A_X_Ref + delta_AX; % Actual non labile mass anabolism
            C_X = C_X_Ref + delta_CX; % Actual non labile mass catabolism

            U_D_F = Y_F_Ref/Y_Ref;
            U_D_P = Y_P_Ref/Y_Ref;
            U_D_H = Y_H_Ref/Y_Ref;
            U_D_L = Y_L_Ref/Y_Ref;
            Y_P = Y_P_Ref + U_D_P*delta_Y_D;
            Y_H = Y_H_Ref + U_D_H*delta_Y_D;
            Y_L = Y_L_Ref + U_D_L*delta_Y_D;

            % Metabolic states (body mass)
            Delta_x1 = A_W/e_W;
            Delta_x2 = P/e_U;
            Delta_x3 = A_X/e_Xa - C_X/e_Xc;
            Delta_x4 = (DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)))/ ...
                DMC - k_0*(x_4(n) - delta*x_1(n));
            % Priority states
            Delta_x5 = -((4*W_M^(1/4)*(x_1(n) + Delta_x1)^(3/4))^(-1))*Delta_x1;
            Delta_x6 = sigma*x_6(n)*(1 - x_6(n));
            Delta_x7 = alpha*log(Z/x_7(n))*x_7(n);
            Delta_x8 = - miu*x_8(n);
            Delta_x9 = miu*x_8(n) - (landa_0 + landa_1/(1 + ...
                (((x_3(n) + Delta_x3)/(x_1(n) + Delta_x1))/X_s)^5) + gamma*x_7(n))*x_9(n);
            Delta_x10 = - Delta_x5 - Delta_x6 - Delta_x7 - Delta_x8 - Delta_x9;

            x_1(n+1) = x_1(n) + Delta_x1; % Non-labile body mass (kg)
            x_2(n+1) = x_2(n) + Delta_x2; % Gravid uterus mass (kg)
            x_3(n+1) = x_3(n) + Delta_x3; % Labile body mass (kg)
            x_4(n+1) = x_4(n) + Delta_x4; % Digestive tract contents mass (kg)
            x_5(n+1) = x_5(n) + Delta_x5; % Growth priority
            x_6(n+1) = x_6(n) + Delta_x6; % Aging priority
            x_7(n+1) = x_7(n) + Delta_x7; % Unborn priority
            x_8(n+1) = x_8(n) + Delta_x8; % Newborn priority
            x_9(n+1) = x_9(n) + Delta_x9; % Suckling priority
            x_10(n+1) = x_10(n) + Delta_x10; % Reserves priority
            
            % Outputs
            y_1(n) = DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
                (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)); % DMI (kg)
            y_2(n) = x_1(n) + x_3(n) + x_2(n) + x_4(n); % Body mass (kg)
            y_3(n) = (EBF/(1 - exp(-0.0068*(x_1(n) + x_3(n) - EBF)))^3.7235 - 17.9)/39.8; % Body condition score (1-5 scale)
            y_4(n) = ((Y_F_Ref + U_D_F*delta_Y_D)/e_F + delta_Y_X/(0.75*e_F)) + ...
                Y_P/e_P + Y_H/e_H + Y_L/e_L; % Milk production (kg)
            y_5(n) = y_1(n)*(14 - 0.375*u*EE + 0.224*u*NDF); % Enteric methane production (g)

            % Days in milk clock
            c_1(n+1) = c_1(n) + 1;
    end
    %% Guards and Resets
    % conception
    if mode == 1 && n == s_1 % prevent from unrealistic start of reprodctive cycles in old animals
        q_3 = 1;
        x_7(n+1) = x_7(n) + epsilon;
        x_6(n+1) = x_6(n) + 1e-3;
        x_10(n+1) = x_10(n) - epsilon - 1e-3;
        mode = 2;
    end

    % Parturition
    if x_7(n+1) >= 1-(x_5(n+1)+x_6(n+1))-epsilon
        t_P = n + 1;
        s_1 = t_P + PCI;
        x_7(n+1) = 0;
        x_8(n+1) = x_8(n) + x_7(n);
        x_2(n+1) = 0;
        x_10(n+1) = x_10(n+1) + Delta_x7;
        mode = 3;
    end

    % prevent from unrealistic start of reprodctive cycles in old animals
    if mode == 3 && n == s_1 && x_6(n+1) < 0.2
        q_3 = q_3 + 1;
        x_7(n+1) = x_7(n) + epsilon;
        x_10(n+1) = x_10(n) - epsilon;
        mode = 4;
    end

    % the cow is too old to be pregnant again
    if mode == 3 && x_6(n+1) > 0.2
        disp('Cow is old')
        break
    end

    % drying off
    if c_1(n+1) >= 320 && mode == 4
        c_1(n+1) = 0;
        mode = 2;
    end

end

%% Plots
figure()
subplot(5, 2, 1)
plot(x_1, '.', LineWidth=2)
ylabel('W(kg)')
xlabel('time (day)')
subplot(5, 2, 2)
plot(x_2, '.', LineWidth=2)
ylabel('GU(kg)')
xlabel('time (day)')
subplot(5, 2, 3)
plot(x_3, '.', LineWidth=2)
ylabel('X(kg)')
xlabel('time (day)')
subplot(5, 2, 4)
plot(x_4, '.', LineWidth=2)
ylabel('DT(kg)')
xlabel('time (day)')
subplot(5, 2, 5)
plot(x_5, '.', LineWidth=2)
ylabel('G')
xlabel('time (day)')
subplot(5, 2, 6)
plot(x_6, '.', LineWidth=2)
ylabel('A')
xlabel('time (day)')
subplot(5, 2, 7)
plot(x_7, '.', LineWidth=2)
ylabel('U')
xlabel('time (day)')
subplot(5, 2, 8)
plot(x_8, '.', LineWidth=2)
ylabel('N')
xlabel('time (day)')
subplot(5, 2, 9)
plot(x_9, '.', LineWidth=2)
ylabel('S')
xlabel('time (day)')
subplot(5, 2, 10)
plot(x_10, '.', LineWidth=2)
ylabel('R')
xlabel('time (day)')

figure()
subplot(3, 2, 1)
plot(y_1, '.', LineWidth=2)
ylabel('DMI(kg)')
xlabel('time (day)')
subplot(3, 2, 2)
plot(y_2, '.', LineWidth=2)
ylabel('BW(kg)')
xlabel('time (day)')
subplot(3, 2, 3)
plot(y_3, '.', LineWidth=2)
ylabel('BCS')
xlabel('time (day)')
subplot(3, 2, 4)
plot(y_4, '.', LineWidth=2)
ylabel('Milk(kg)')
xlabel('time (day)')
subplot(3, 2, 5)
plot(y_5, '.', LineWidth=2)
ylabel('Methane(g)')
xlabel('time (day)')


function y = smooth(x)
y = (tanh(200*x)+1)/2;
end
