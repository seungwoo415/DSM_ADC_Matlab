%% CIFF Flow with SC-aware 'a' Coefficient Matching 
% This script designs a 2nd-order CIFF modulator, scales it for maximum 
% stable amplitude, and then re-calculates coefficients to match physical 
% switched-capacitor constraints. 

% ---- 1. Specifications ---- 
%order = 2; 
%osr   = 512; 
%opt   = 1;          % Use 1 for optimized NTF zeros 
%hInf  = 1.5;        % Lee criterion for stability (robustness) 
%arch  = 'CIFF'; 
%nLev  = 2;          % Number of quantizer levels (2 for 1-bit) 
%xLim  = [1, 1];     % State limits for dynamic range scaling 

% ---- 2. Synthesize NTF and Realize Initial Ideal Coefficients ---- 
%ntf = synthesizeNTF(order, osr, opt, hInf); 
%[a, g, b, c] = realizeNTF(ntf, arch); 

% ---- 3. Scale for Dynamic Range (Finds Maximum Stable Amplitude) ---- 
%abcd = stuffABCD(a, g, b, c, arch); 
%[abcdScaled, uMax] = scaleABCD(abcd, nLev, 0, xLim); 

clear; clc;

dsm = dsm_ntf();
order = 2; 
arch = 'CIFF'; 

% ---- 4. Define Physical Target and Find Optimal Scaling ---- 
% Define the target for the integrator gains 'a' based on physical Cs/Ci ratios. 
%aTarget = [0.5, 0.5]; 
b1c2target = [0.4, 0.2]; 

% Set up the optimization to find the similarity transform scaling factors. 
sInit = [1, 1]; % Initial guess for scaling factors [s1, s2] 
opts = optimset('TolX', 1e-4, 'Display', 'off'); 

% Use fminsearch to find the optimal scaling factors 's' that make the 
% resulting 'a' coefficients match aTarget. 
sOpt = fminsearch(@(s) costFunction(s, dsm.ABCDs, b1c2target, arch), sInit, opts); 

% ---- 5. Apply Optimal Scaling and Get Final, Realizable Coefficients ---- 
sOptMatrix = diag(sOpt); 

% Apply the similarity transform: A'=S*A*inv(S), B'=S*B, C'=C*inv(S) 
abcdFinal = [sOptMatrix * dsm.ABCDs(1:order, 1:order) / sOptMatrix, sOptMatrix * dsm.ABCDs(1:order, order+1:end); ... 
    dsm.ABCDs(order+1:end, 1:order) / sOptMatrix, dsm.ABCDs(order+1:end, order+1:end)]; 

[aFinal, gFinal, bFinal, cFinal] = mapABCD(abcdFinal, arch);

% rerun stability sim 
% dynamic range scaling 
figure(6); clf; 
%ABCD0 = ABCD;
%swing = 0.5;
%[ABCDopt, umax] = scaleABCD(abcdFinal,n_lev, [], swing);
%[as,gs,bs,cs] = mapABCD(ABCDopt, form);
fprintf('Verifying dynamic range scaling... \n');
umax = dsm.umax;
u = linspace(0,0.9*umax,30);
%N0 = 50; 
%f0 = 0;
%test_tone = cos(2*pi*f0*(0:N-1));
%test_tone(1:N0) = test_tone(1:N0) .* (0.5-0.5*cos(2*pi/N0*[0:N0-1]));
maxima = zeros(order,length(u));
T = ones(1, 1e4);
for i = 1:length(u)
    ui = u(i);
    [v,xn,xmax] = simulateDSM( ui(T), abcdFinal);
    maxima(:,i) = xmax(:);
    if any(xmax>1e2)
        fprintf('Warning, umax from scaleABCD was too high.\n');
        umax = ui;
        u = u(1:i);
        maxima = maxima(:,1:i);
        break;
    end
end
colors = hsv(order);
cmd = 'legend( handles';
handles = zeros(1,order);
for i = 1:order
    handles(i) = plot(u,maxima(i,:),'--','color',colors(i,:));
    if i==1
        hold on;
    end
    cmd = [ cmd ',''State ' num2str(i) '''' ]; 
    plot(u,maxima(i,:),'o','color',colors(i,:));
end
hold off; grid on;
xlabel('DC Input (u)'); 
ylabel('Maximum State Variables (xmax)')
title('Optimized State Maxima vs Input'); 
%text(umax/2,0.05,'DC Input','Hor','cen','Vert','mid');
figureMagic([ 0 umax],[],[], [0 1.2],0.1,2, [3 3]);
set(gca,'position', [0.15, 0.15, 0.8, 0.8]);
cmd = [cmd ');'];
eval(cmd);

% ---- 6. Report Final Coefficients ---- 
% Helper to format numeric vectors
fmtvec = @(v) strjoin(compose('%.4f', v), ' ');

% Single fprintf that prints all lines in one output block
fprintf(['Final CIFF Coefficients (SC-aware and Robust):\n' ...
    '  a = [%s]\n' ...
    '  g = [%s]\n' ...
    '  b = [%s] (b1 Target: [%.2f])\n' ...
    '  c = [%s] (c2 Target: [%.2f])\n' ...
    '\nMax Stable Input (MSA) is approx. uMax = %.3f (normalized amplitude)\n'], ...
    fmtvec(aFinal), fmtvec(gFinal), ...
    fmtvec(bFinal), b1c2target(1), ...
    fmtvec(cFinal), b1c2target(2), ...
    umax); 

%% Helper function for fminsearch optimization 
function err = costFunction(s, abcdMatrix, b1c2Target, arch) 
% This function calculates the error between the current 'a' 
% coefficients and the target 'a' for a given scaling vector 's'. 

%order = size(aTarget, 2); 
order = 2;
sMatrix = diag(s); 

% Apply the similarity transform to the state-space matrix 
abcdTemp = [sMatrix * abcdMatrix(1:order, 1:order) / sMatrix, sMatrix * abcdMatrix(1:order, order+1:end); ... 
    abcdMatrix(order+1:end, 1:order) / sMatrix, abcdMatrix(order+1:end, order+1:end)]; 

% Map back to coefficients to see the effect of our scaling 
%[aCurrent, ~, ~, ~] = mapABCD(abcdTemp, arch); 
[~, ~, bCurrent, cCurrent] = mapABCD(abcdTemp, arch);

% Calculate the error (how far are we from our target?) 
%err = norm(aCurrent - aTarget); 
err = norm([bCurrent(1) - b1c2Target(1), cCurrent(2) - b1c2Target(2)]);
end 