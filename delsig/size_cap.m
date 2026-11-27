clear; clc;
%dsm = dsm_ntf(); 

b1 = 0.4;
a1 = 1.937;
a2 = 2.704;
c2 = 0.2;

OSR = 512; 
M = 1;
Vdd = 1.8;
Vref = Vdd;
FullScale = Vdd;
DR = 86 + 6; % Dynamic range in dB, plus 3-dB margin
k = 1.38e-23; T = 300; kT = k*T;
% First stage values based on kT/C noise
v_n2 = (FullScale/2)^2/2 / undbp(DR); % = 2kT/(OSR*C1)

C1 = (2*kT)/(OSR*v_n2);

% b1/c1 = C1/C2 * VDD 
C2 = (C1/b1) * (FullScale/M); 

% c2 = C3/C4 * VDD use small value 

% a1, a2 

fprintf('C1 = %.3f pF\n', C1 * 1e12);
fprintf('C2 = %.3f pF\n', C2 * 1e12);