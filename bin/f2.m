function[xs] = f2(xs, us, p)

%% Initial states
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
% from CVB
DM =  [165;     450;    398;    863;    877;    897;    912;    265;    867]/1000;
DOM = [740;     704;    724;    882;    843;   711;     796;    609;    877]/1000;

% feed intake characteristic
den = 0;
num = 0;
for h = 1:length(us)
    num = num + us(h)*DOM(h);
    den = den + us(h);
end
e_D = 4.1855*(4.29*num/den - 0.31); % Dietary ME content (DM basis) (MJ/kg)
e_D_Ref = 11.297; % Reference Dietary content
DMC = sum(us)/sum(us./DM);

x_5(1) = 1 - (p.W_B/p.W_M)^(1/4);

e_Xa = (39.748*p.beta_X + 3.75*23.849*0.22*(1 - p.beta_X))/0.75; % metabolizable energy requirement for the storage of 1 kg X
e_Xc = (39.748*p.beta_X + 23.849*0.22*(1 - p.beta_X))*0.82; % metabolizable energy supply by the mobilization of 1kg X


M_Ref = p.e_M*(xs(1) + xs(3) + xs(2) + xs(4))^0.75; % Maintenance energy requirement
% Change in Labile body mass
dX_Ref = (1 - xs(5))^p.P_x*(p.b_0*(1 - (xs(3)/p.W_M)/p.X_M)*xs(10) - p.m_0*xs(8)*xs(3)*p.nu_x);

% dx = reference balance of labile body mass - reference mobilization of labile body mass
A_X_Ref = e_Xa*dX_Ref*smooth(dX_Ref);
C_X_Ref = -e_Xc*dX_Ref*smooth(-dX_Ref);

Delta_x11 = xs(7) - xs(11);
dGU_Ref = Delta_x11*p.W_B/p.psi; % change rate of Gravid uterus weight
P_Ref = p.e_U*(dGU_Ref); % Pregnancy energy requirement
Y_Ref = 0; % Milk energy requirement
% energy requirement
I_Ref = (M_Ref + P_Ref + A_X_Ref - C_X_Ref)/(1 - xs(5)*(xs(5) + xs(6) + xs(10)));
A_W_Ref = xs(5)*(xs(5) + xs(6) + xs(10))*I_Ref; % Energy for non-labile mass growth

X_L = xs(3)/xs(1); % Labile to non-labile body mass ratio
DMI_Ref = I_Ref/e_D; % Dry matter intake reference
DMIC = (e_D/e_D_Ref)*I_Ref/e_D_Ref;
q = 1/(1 + (X_L/p.X_l)^5);

prot_w = 0.22*(1 - p.beta_W*(xs(1)/p.W_M)); % protein contents of body compartments W
e_W = (39.748*p.beta_W*(xs(1)/p.W_M) + 3.75*23.849*prot_w)/0.75; % metabolizable energy requirement for the storage of 1 kg W

% regulating sub model
I = e_D*(DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
    (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref))); % Actual metabolizable energy intake
delta_I = I - I_Ref; % differences between actual ME intake and reference cow
f = I/I_Ref;
Psi = 1/(1 + f^20);

% Partitioning function for energy flows (Y: milk, P: Pregnancy, AW:
% Growth, M: maintenace, CX & AX: body fat)
Theta_Y = xs(9)*(1 - Psi) - (xs(9)*(1 - Psi) - Y_Ref/I_Ref*Psi)/(1 + (X_L/p.X_Y)^p.theta_Y);
Theta_P = (P_Ref/I_Ref*Psi)/(1 + (X_L/p.X_p)^p.theta_P);
Theta_AW = xs(5)*(1 - Psi) - ...
    (xs(5)*(1 - Psi) - xs(5)/x_5(1)*(1 - Psi) - A_W_Ref/I_Ref*Psi)/(1 + (X_L/p.X_AW)^p.theta_AW);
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

%%
% metabolic states (body mass)
Delta_x1 = A_W/e_W;
Delta_x2 = P/p.e_U;
Delta_x3 = A_X/e_Xa - C_X/e_Xc;
Delta_x4 = (DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
    (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)))/ ...
    DMC - p.k_0*(xs(4) - p.delta*xs(1));
% priority states
Delta_x5 = -((4*p.W_M^(1/4)*(xs(1) + Delta_x1)^(3/4))^(-1))*Delta_x1;
Delta_x6 = p.sigma*xs(6)*(1 - xs(6));
Delta_x7 = p.alpha*log(p.Z/xs(7))*xs(7);
Delta_x8 = 0;
Delta_x9 = -(p.landa_0 + p.landa_1/(1 + ...
    (((xs(3) + Delta_x3)/(xs(1) + Delta_x1))/p.X_s)^5) + p.gamma*xs(7) + p.tau)*xs(9);
Delta_x10 = - Delta_x5 - Delta_x6 - Delta_x7 - Delta_x8 - Delta_x9;

xs(1) = xs(1) + Delta_x1; % Non-labile body mass (kg)
xs(2) = xs(2) + Delta_x2; % Gravid uterus mass (kg)
xs(3) = xs(3) + Delta_x3; % Labile body mass (kg)
xs(4) = xs(4) + Delta_x4; % Digestive tract contents mass (kg)
xs(5) = xs(5) + Delta_x5; % Growth priority
xs(6) = xs(6) + Delta_x6; % Aging priority
xs(11) = xs(7);
xs(7) = xs(7) + Delta_x7; % Unborn priority
xs(8) = xs(8) + Delta_x8; % Newborn priority
xs(9) = xs(9) + Delta_x9; % Suckling priority
xs(10) = xs(10) + Delta_x10; % Reserves priority


end

function y = smooth(x)
y = (tanh(200*x)+1)/2;
end
