function dsm = dsm_ntf()

%[b,a]=butter(2,1/64,'high') 
%b_normalized = b/b(1) 

clear; clc; close all;

% specs 
order = 2; 
OSR = 512; 
N = 16384;  
fB = ceil(N/(2*OSR)); ftest = max(3, floor(0.5*fB)); 
u = undbv(-3) * sin(2 * pi * ftest/N* [0:N-1]); 
n_lev = 2;
opt = 1; 
hInf = 1.5; 
form = 'CIFF'; 

% generate NTF 
ntf = synthesizeNTF(order, OSR, opt, hInf); 
[a,g,b,c] = realizeNTF(ntf,form);

% plot the poles and zeros 
figure(1); clf;
plotPZ(ntf);
set(1,'name','NTF');
title('Poles and zeros of a 2nd-order modulator');

ABCD = stuffABCD(a, g, b, c, form); 

[ntf,stf] = calculateTF(ABCD);

% time domain simulation
figure(2); clf; 
set(2,'name','Time Domain')
set(2,'numbertitle','off');
%set(2,'MenuBar','none');
t = 1:N; 
M = 1;
Ftest = 0.15/OSR; % fB = 1/(2*OSR), Ftest is 0.3*fB
u1 = undbv(-3)*sin( 2*pi*Ftest*t ); % -3 dBFS
[v, xn, xmay, y]= simulateDSM(u1,ABCD,n_lev);
dsm.xn = xn;
dsm.xmay = xmay; 
dsm.y = y;
h = stairs( t, u1, 'g');
set(h,'Linewidth',1);
hold on;
h = stairs( t, v, 'b');
set(h,'Linewidth',1);
figureMagic([1200 1290],10,2, [-M M],0.1,1);
axis([1200 1290 -(M+0.25) M+0.25])
%set(gcf, 'Name', 'Output');
xlabel('Cycles (Samples)');
ylabel('Amplitude');
title('Time Domain of Input/Output')

% Integrator state trajectories
figure(6); clf;

plot(dsm.xn(1,:), 'DisplayName', 'Integrator 1');
hold on;
plot(dsm.xn(2,:), 'DisplayName', 'Integrator 2');

legend('Location', 'best');
xlabel('Sample number');
ylabel('Normalized state');
title('Integrator State Trajectories');
grid on;

% Integrator state distributions
figure(7); clf;

histogram(dsm.xn(1,:), 100, ...
    'DisplayName', 'Integrator 1');
hold on;
histogram(dsm.xn(2,:), 100, ...
    'DisplayName', 'Integrator 2');

legend('Location', 'best');
xlabel('Normalized state');
ylabel('Count');
title('Integrator State Distributions');
grid on;

%[snr,amp] = simulateSNR(ABCD,OSR);

% run DSM
%[v, xn, xmax, y] = simulateDSM(u, ABCD, n_lev);

% frequency domain simulation
figure(3); clf;
spec = fft(v .* ds_hann(N)) / (N/4);
%spec = fft(v)/ (N/2);
plot(dbv(spec));
axis([0 N/2 -120 0]);
title('Spectrum of Modulator Output');
xlabel('Frequency Bin');
ylabel('dBV');
xlim([0, N/15]);
grid on; 

% calculate SQNR plot 
figure(4); clf; 
set(4,'name','SQNR vs Input Level')
set(4,'numbertitle','off');

if n_lev == 2
    [snr_pred,amp_pred] = predictSNR(ntf,OSR);
    plot(amp_pred,snr_pred,'-');
    hold on;
end 

[snr,amp] = simulateSNR(ABCD,OSR,[],0,n_lev);
h = plot(amp,snr,'ob', 'Linewidth', 1);
set(h, 'MarkerSize',5);
figureMagic([-120 0], 10, 2, [0 120], 10, 2, [3 3]);
xlabel('Input Level (dBFS)');
ylabel('SQNR (dB)'); 
title('SQNR vs Input Level'); 
[peak_snr,peak_amp] = peakSNR(snr,amp);
msg = sprintf('Peak SQNR = %4.1fdB \n@ A = %4.1f dBFS',peak_snr,peak_amp);
h = text(-60,117,msg,'hor','cen', 'vertical','top'); 

% dynamic range scaling 
figure(5); clf; 
%ABCD0 = ABCD;
xLim = [0.515, 2.17];
[ABCDs, umax] = scaleABCD(ABCD,n_lev, [], xLim);
[as,gs,bs,cs] = mapABCD(ABCDs, form);
fprintf('Verifying dynamic range scaling... \n');

% time domain simulation of scaled coefficients
figure(8); clf; 
set(8,'name','Time Domain')
set(8,'numbertitle','off');
%set(2,'MenuBar','none');
t = 1:N; 
M = 1;
Ftest = 0.15/OSR; % fB = 1/(2*OSR), Ftest is 0.3*fB
u1 = undbv(-3)*sin( 2*pi*Ftest*t ); % -3 dBFS
[v_scaled, xn_scaled, xmay_scaled, y_scaled]= simulateDSM(u1,ABCDs,n_lev);
dsm.xn_scaled = xn_scaled;
dsm.xmay_scaled = xmay_scaled; 
dsm.y_scaled = y_scaled;
h = stairs( t, u1, 'g');
set(h,'Linewidth',1);
hold on;
h = stairs( t, v_scaled, 'b');
set(h,'Linewidth',1);
figureMagic([1200 1290],10,2, [-M M],0.1,1);
axis([1200 1290 -(M+0.25) M+0.25])
%set(gcf, 'Name', 'Output');
xlabel('Cycles (Samples)');
ylabel('Amplitude');
title('Time Domain of Input/Output')

% Integrator state trajectories of scaled coefficients
figure(9); clf;

plot(dsm.xn_scaled(1,:), 'DisplayName', 'Integrator 1');
hold on;
plot(dsm.xn_scaled(2,:), 'DisplayName', 'Integrator 2');

legend('Location', 'best');
xlabel('Sample number');
ylabel('Normalized state');
title('Integrator State Trajectories');
grid on;

% Integrator state distributions
figure(10); clf;

histogram(dsm.xn_scaled(1,:), 100, ...
    'DisplayName', 'Integrator 1');
hold on;
histogram(dsm.xn_scaled(2,:), 100, ...
    'DisplayName', 'Integrator 2');

legend('Location', 'best');
xlabel('Normalized state');
ylabel('Count');
title('Scaled Integrator State Distributions');
grid on;




u = linspace(0,0.9*umax,30);
%N0 = 50; 
%f0 = 0;
%test_tone = cos(2*pi*f0*(0:N-1));
%test_tone(1:N0) = test_tone(1:N0) .* (0.5-0.5*cos(2*pi/N0*[0:N0-1]));
maxima = zeros(order,length(u));
T = ones(1, 1e4);
for i = 1:length(u)
    ui = u(i);
    [v,xn,xmax] = simulateDSM( ui(T), ABCDs);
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
figure(5); clf;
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
title('State Maxima vs Input'); 
%text(umax/2,0.05,'DC Input','Hor','cen','Vert','mid');
figureMagic([ 0 umax],[],[], [0 1.2],0.1,2, [3 3]);
set(gca,'position', [0.15, 0.15, 0.8, 0.8]);
cmd = [cmd ');'];
eval(cmd); 

[ntfs,stfs] = calculateTF(ABCDs);



dsm.nlev = n_lev;
dsm.ntf = ntf;
dsm.ABCD = ABCD;
dsm.ABCDs = ABCDs; 
dsm.amp = amp;
dsm.snr = snr;
dsm.umax = umax;
dsm.peak_snr = peak_snr;
dsm.ntf = ntf; 
dsm.stf = stf; 
dsm.ntfs = ntfs; 
dsm.stfs = stfs; 
dsm.xmax = xmax; 

dsm.coefficients.a = a;
dsm.coefficients.g = g;
dsm.coefficients.b = b;
dsm.coefficients.c = c;

dsm.coefficients.as = as;
dsm.coefficients.gs = gs;
dsm.coefficients.bs = bs;
dsm.coefficients.cs = cs; 

fprintf('\n--- DSM Performance & System Metrics ---\n');
fprintf('Quantizer Levels (n_lev) : %d\n', dsm.nlev);
fprintf('Max Stable Input (umax)  : %.4f\n', dsm.umax);
fprintf('Peak SQNR                : %.2f dB\n', dsm.peak_snr);

fprintf('\n--- State-Space Matrix (ABCD) ---\n');
display(dsm.ABCD);

fprintf('\n--- Transfer Functions ---\n');
disp('Unscaled NTF:');
display(dsm.ntf);

disp('Unscaled STF:');
display(dsm.stf); 

disp('Scaled NTF:');
display(dsm.ntfs);

disp('Scaled STF:');
display(dsm.stfs);

fprintf('\n--- Individual Coefficient Values ---\n');

% Print unscaled coefficients
disp('Unscaled (a, b, c, g):');
for i = 1:length(dsm.coefficients.a)
    fprintf('  a(%d) = %.6f\n', i, dsm.coefficients.a(i));
end
for i = 1:length(dsm.coefficients.b)
    fprintf('  b(%d) = %.6f\n', i, dsm.coefficients.b(i));
end
for i = 1:length(dsm.coefficients.c)
    fprintf('  c(%d) = %.6f\n', i, dsm.coefficients.c(i));
end
fprintf('  g = %.6f\n', dsm.coefficients.g);

% Print scaled coefficients 
fprintf('\nScaled (as, bs, cs, gs):\n');
for i = 1:length(dsm.coefficients.as)
    fprintf('  as(%d) = %.6f\n', i, dsm.coefficients.as(i));
end
for i = 1:length(dsm.coefficients.bs)
    fprintf('  bs(%d) = %.6f\n', i, dsm.coefficients.bs(i));
end
for i = 1:length(dsm.coefficients.cs)
    fprintf('  cs(%d) = %.6f\n', i, dsm.coefficients.cs(i));
end
fprintf('  gs = %.6f\n', dsm.coefficients.gs);

fprintf("done"); 


