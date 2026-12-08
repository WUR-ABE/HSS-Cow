function[ys] = g3(xs, us, p)

%% states
% Continuous states
% xs(1): Non-labile body mass
% xs(2): Gravid uterus weight
% xs(3): Labile body mass
% xs(4): Digestive tract contents weight
% xs(5): Growth priority
% xs(6): Aging priority
% xs(7): Unborn priority
% xs(8): Newborn priority
% xs(9): Suckling priority
% xs(10): Reserve priority

%% feed characteristics
NDF = [494;     539;    352;    128;    119;    260;    313;    506;    135]/1000; % Neutral Detergent Fiber
EE  = [38;      36;     33;     43;     17;     20;     8;      104;    17]/1000;  % Ether Extract
DOM = [740;     704;    724;    882;    843;   711;     796;    609;    877]/1000; % Digestible organic matter

% metabolizable energy intake
den = 0;
num = 0;
for h = 1:length(us)
    num = num + us(h)*DOM(h);
    den = den + us(h);
end
e_D = 4.1855*(4.29*num/den - 0.31); % Dietary ME content (DM basis) (MJ/kg)
e_D_Ref = 11.297; % Reference Dietary content

e_Xa = (39.748*p.beta_X + 3.75*23.849*0.22*(1 - p.beta_X))/0.75; % metabolizable energy requirement for the storage of 1 kg X
e_Xc = (39.748*p.beta_X + 23.849*0.22*(1 - p.beta_X))*0.82; % metabolizable energy supply by the mobilization of 1kg X
x_5(1) = 1 - (p.W_B/p.W_M)^(1/4);

%% mode initialization
M_Ref = p.e_M*(xs(1) + xs(3) + xs(2) + xs(4))^0.75; % Maintenance energy requirement
% Change in Labile body mass
dX_Ref = (1 - xs(5))^p.P_x*(p.b_0*(1 - ...
    (xs(3)/p.W_M)/p.X_M)*xs(10) - p.m_0*xs(8)*xs(3)*p.nu_x);

% dx = reference balance of labile body mass - reference mobilization of labile body mass
A_X_Ref = e_Xa*dX_Ref*smooth(dX_Ref);
C_X_Ref = -e_Xc*dX_Ref*smooth(-dX_Ref);

dGU_Ref = 0; % change rate of Gravid uterus weight
P_Ref  = p.e_U*(dGU_Ref); % Pregnancy energy requirement

% Milk production
% daily yield of milk constituent: Fat, protein, water, lactose
MY_F_Ref = (1 - xs(5))^p.P_y*(p.k_fn*xs(8)^p.y_fn + p.k_fs*xs(9)^p.y_fs)*p.W_M*p.nu_y*p.nu_f;
MY_P_Ref = (1 - xs(5))^p.P_y*(p.k_pn*xs(8)^p.y_pn + p.k_ps*xs(9)^p.y_ps)*p.W_M*p.nu_y*p.nu_p;
MY_H_Ref = (1 - xs(5))^p.P_y*(p.k_hn*xs(8)^p.y_hn + p.k_hs*xs(9)^p.y_hs)*p.W_M*p.nu_y*p.nu_h;
MY_L_Ref = (1 - xs(5))^p.P_y*(p.k_ln*xs(8)^p.y_ln + p.k_ls*xs(9)^p.y_ls)*p.W_M*p.nu_y*p.nu_l;

% Milk energy requirement
Y_Ref = p.e_F*MY_F_Ref + p.e_P*MY_P_Ref + p.e_H*MY_H_Ref + p.e_L*MY_L_Ref;
Y_F_Ref = p.e_F*MY_F_Ref; % energy requirement for fat yield
Y_P_Ref = p.e_P*MY_P_Ref; % energy requirement for protein yield
Y_H_Ref = p.e_H*MY_H_Ref; % energy requirement for water yield
Y_L_Ref = p.e_L*MY_L_Ref; % energy requirement for lactose yield

% energy requirement
I_Ref = (M_Ref + Y_Ref + P_Ref + A_X_Ref - C_X_Ref)/...
    (1 - xs(5)*(xs(5) + xs(6) + xs(10)));
A_W_Ref = xs(5)*(xs(5) + xs(6) + xs(10))*I_Ref; % Energy for non-labile mass growth

X_L = xs(3)/xs(1); % Labile to non-labile body mass ratio
DMI_Ref = I_Ref/e_D; % Dry matter intake reference
DMIC = (e_D/e_D_Ref)*I_Ref/e_D_Ref; % Dry matter capacity
q = 1/(1 + (X_L/p.X_l)^5);
EBF = p.beta_W*xs(1)*xs(1)/p.W_M + p.beta_X*xs(3); % empty body fat content (kg)

% regulating sub model (allocation in Puillet)
I = e_D*(DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
    (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref))); % Actual metabolizable energy intake
delta_I = I - I_Ref; % differences between actual ME intake and reference cow
f = I/I_Ref;
Psi = 1/(1 + f^20);

% Partitioning function for energy flows (Y: milk, P: Pregnancy, AW:
% Growth, M: maintenace, CX & AX: body fat)
Theta_Y = xs(9)*(1 - Psi) - ...
    (xs(9)*(1 - Psi) - Y_Ref/I_Ref*Psi)/(1 + (X_L/p.X_Y)^p.theta_Y);
Theta_P = (P_Ref/I_Ref*Psi)/(1 + (X_L/p.X_p)^p.theta_P);
Theta_AW = xs(5)*(1 - Psi) - (xs(5)*(1 - Psi) - ...
    xs(5)/x_5(1)*(1 - Psi) - A_W_Ref/I_Ref*Psi)/(1 + (X_L/p.X_AW)^p.theta_AW);
Theta_M = 0;
Theta_X = 1 - (Theta_Y + Theta_P + Theta_M + Theta_AW);
delta_BX = delta_I*Theta_X;
delta_AX = -A_X_Ref*smooth(-A_X_Ref - delta_BX + C_X_Ref) + ...
    (delta_BX - C_X_Ref)*smooth(delta_BX - C_X_Ref + A_X_Ref);
delta_CX = (-delta_BX - A_X_Ref)*smooth(-delta_BX - A_X_Ref + C_X_Ref) + ...
    -C_X_Ref*smooth(-C_X_Ref + delta_BX + A_X_Ref);
delta_AW = Theta_AW*delta_I;
delta_M = 0;
delta_P = delta_I*Theta_P;
delta_Y_D = (delta_I - delta_M - delta_P - delta_AW - delta_AX);
delta_Y_X = delta_CX;

U_D_F = Y_F_Ref/Y_Ref;
U_D_P = Y_P_Ref/Y_Ref;
U_D_H = Y_H_Ref/Y_Ref;
U_D_L = Y_L_Ref/Y_Ref;
Y_P_e = Y_P_Ref + U_D_P*delta_Y_D;
Y_H = Y_H_Ref + U_D_H*delta_Y_D;
Y_L = Y_L_Ref + U_D_L*delta_Y_D;


%% Outputs
y_1 = DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
    (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)); % DMI (kg)

y_2 = xs(1) + xs(3) + xs(2) + xs(4); % Body mass (kg)

y_3 = (EBF/(1 - exp(-0.0068*(xs(1) + xs(3) - EBF)))^3.7235 - 17.9)/39.8; % Body condition score (1-5)

y_4 = ((Y_F_Ref + U_D_F*delta_Y_D)/p.e_F + delta_Y_X/(0.75*p.e_F)) + ...
    Y_P_e/p.e_P + Y_H/p.e_H + Y_L/p.e_L; % Milk production (kg)

y_5 = y_1*(14 - 0.375*us'*EE + 0.224*us'*NDF); % Enteric methane production (g)

y_6 = ((Y_F_Ref + U_D_F*delta_Y_D)/p.e_F + delta_Y_X/(0.75*p.e_F)); % milk fat (kg)

y_7 =  Y_P_e/p.e_P; % Milk protein (kg)

ys = [y_1; y_2; y_3; y_4; y_5; y_6; y_7];

end

function y = smooth(x)
y = (tanh(200*x)+1)/2;
end
