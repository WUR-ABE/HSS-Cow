function[ys] = g2(xs, us, p)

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

%% mode initialization
M_Ref = p.e_M*(xs(1) + xs(3) + xs(2) + xs(4))^0.75; % Maintenance energy requirement
% Change in Labile body mass
dX_Ref = (1 - xs(5))^p.P_x*(p.b_0*(1 - (xs(3)/p.W_M)/p.X_M)*xs(10) - p.m_0*xs(8)*xs(3)*p.nu_x);

% dx = reference balance of labile body mass - reference mobilization of labile body mass
A_X_Ref = e_Xa*dX_Ref*smooth(dX_Ref);
C_X_Ref = -e_Xc*dX_Ref*smooth(-dX_Ref);

dGU_Ref = (xs(7) - xs(11))*p.W_B/p.psi; % change rate of Gravid uterus weight
P_Ref = p.e_U*(dGU_Ref); % Pregnancy energy requirement

% energy requirement
I_Ref = (M_Ref + P_Ref + A_X_Ref - C_X_Ref)/...
    (1 - xs(5)*(xs(5) + xs(6) + xs(10)));

X_L = xs(3)/xs(1); % Labile to non-labile body mass ratio
DMI_Ref = I_Ref/e_D; % Dry matter intake reference
DMIC = (e_D/e_D_Ref)*I_Ref/e_D_Ref;
q = 1/(1 + (X_L/p.X_l)^5);
EBF = p.beta_W*xs(1)*xs(1)/p.W_M + p.beta_X*xs(3); % empty body fat content (kg)

%% Outputs
y_1 = DMIC*smooth(q*DMIC + (1 - q)*DMI_Ref - DMIC) + ...
    (q*DMIC + (1 - q)*DMI_Ref)*smooth(DMIC - (q*DMIC + (1 - q)*DMI_Ref)); % DMI (kg)

y_2 = xs(1) + xs(3) + xs(2) + xs(4); % Body mass (kg)

% Body condition score (1-5)
y_3 = (EBF/(1 - exp(-0.0068*(xs(1) + xs(3) - EBF)))^3.7235 - 17.9)/39.8; 

y_4 = 0;                                        % milk production

y_5 = y_1*(14 - 0.375*us'*EE + 0.224*us'*NDF); % Enteric methane production (g)

y_6 = 0; % milk fat (kg)

y_7 = 0; % Milk protein (kg)

ys = [y_1; y_2; y_3; y_4; y_5; y_6; y_7];
end

function y = smooth(x)
y = (tanh(200*x)+1)/2;
end
