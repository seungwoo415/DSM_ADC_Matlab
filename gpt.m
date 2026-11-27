
function dsm = dsm_ntf_new()

clc; close all;

%% 1. Specifications
order = 2;
OSR = 512;
N = 524288;
n_lev = 2;
opt = 1;
hInf = 1.5;

forms = {'CIFF', 'CIFB'};

% State scaling limits
% These are normalized limits, not physical voltages.
xLim = [0.5, 0.5];

% Coherent test tone
fB = ceil(N/(2*OSR));
ftest = max(3, floor(0.5*fB));

t = 0:N-1;
u = undbv(-3)*sin(2*pi*ftest/N*t);

%% 2. Generate common NTF
ntf = synthesizeNTF(order, OSR, opt, hInf);

figure(1); clf;
plotPZ(ntf);
title('Designed NTF: Poles and Zeros');

%% 3. Realize, scale, and simulate each topology
dsm = struct();

dsm.specs = struct( ...
    'order', order, ...
    'OSR', OSR, ...
    'N', N, ...
    'nlev', n_lev, ...
    'hInf', hInf, ...
    'xLim', xLim);

dsm.ntf = ntf;
dsm.u = u;
dsm.t = t;

for k = 1:length(forms)

    form = forms{k};

    % ----- Unscaled realization -----
    [a,g,b,c] = realizeNTF(ntf,form);

    ABCD = stuffABCD(a,g,b,c,form);

    [NTF,STF] = calculateTF(ABCD);

    [v0,xn0,xmax0,y0] = simulateDSM(u,ABCD,n_lev);

    % ----- Dynamic range scaling -----
    [ABCDs,umax] = scaleABCD(ABCD,n_lev,[],xLim);

    % Extract scaled coefficients
    [as,gs,bs,cs] = mapABCD(ABCDs,form);

    % Transfer functions after scaling
    [NTFs,STFs] = calculateTF(ABCDs);

    % Simulate scaled realization
    [v,xn,xmax,y] = simulateDSM(u,ABCDs,n_lev);

    % ----- SQNR versus input amplitude -----
    [snr,amp] = simulateSNR(ABCDs,OSR,[],0,n_lev, 157/2^19, 19);
    [peak_snr,peak_amp] = peakSNR(snr,amp);

    if n_lev == 2
        [snr_pred,amp_pred] = predictSNR(NTFs,OSR);
    else
        snr_pred = [];
        amp_pred = [];
    end

    % ----- Store results -----
    result = struct();

    result.form = form;

    result.ABCD = ABCD;
    result.ABCDs = ABCDs;

    result.NTF = NTF;
    result.STF = STF;
    result.NTFs = NTFs;
    result.STFs = STFs;

    result.umax = umax;

    result.coefficients = struct( ...
        'a',a, 'g',g, 'b',b, 'c',c, ...
        'as',as, 'gs',gs, 'bs',bs, 'cs',cs);

    % Unscaled simulation
    result.v0 = v0;
    result.xn0 = xn0;
    result.xmax0 = xmax0;
    result.y0 = y0;

    % Scaled simulation
    result.v = v;
    result.xn = xn;
    result.xmax = xmax;
    result.y = y;

    result.snr = snr;
    result.amp = amp;
    result.peak_snr = peak_snr;
    result.peak_amp = peak_amp;
    result.snr_pred = snr_pred;
    result.amp_pred = amp_pred;

    dsm.(form) = result;

end

%% 4. Time-domain comparison (scaled)
figure(2); clf;

subplot(2,1,1);
stairs(t,u,'g','LineWidth',1);
hold on;
stairs(t,dsm.CIFF.v,'b','LineWidth',1);
xlim([1200 1290]);
ylim([-1.25 1.25]);
title('CIFF: Input and Output (Scaled)');
xlabel('Sample Number');
ylabel('Amplitude');
legend('Input','Output');
grid on;

subplot(2,1,2);
stairs(t,u,'g','LineWidth',1);
hold on;
stairs(t,dsm.CIFB.v,'r','LineWidth',1);
xlim([1200 1290]);
ylim([-1.25 1.25]);
title('CIFB: Input and Output (Scaled)');
xlabel('Sample Number');
ylabel('Amplitude');
legend('Input','Output');
grid on;

%% 5. Scaled integrator state trajectories
figure(3); clf;

subplot(2,1,1);
plot(t,dsm.CIFF.xn(1,:), ...
    'DisplayName','Integrator 1');
hold on;
plot(t,dsm.CIFF.xn(2,:), ...
    'DisplayName','Integrator 2');
title('CIFF: Scaled Integrator States');
xlabel('Sample Number');
ylabel('Normalized State');
legend('Location','best');
grid on;

subplot(2,1,2);
plot(t,dsm.CIFB.xn(1,:), ...
    'DisplayName','Integrator 1');
hold on;
plot(t,dsm.CIFB.xn(2,:), ...
    'DisplayName','Integrator 2');
title('CIFB: Scaled Integrator States');
xlabel('Sample Number');
ylabel('Normalized State');
legend('Location','best');
grid on;

%% 6. Scaled state distributions
figure(4); clf;

subplot(2,1,1);
histogram(dsm.CIFF.xn(1,:),100, ...
    'DisplayName','Integrator 1');
hold on;
histogram(dsm.CIFF.xn(2,:),100, ...
    'DisplayName','Integrator 2');
title('CIFF: Scaled State Distribution');
xlabel('Normalized State');
ylabel('Count');
legend('Location','best');
grid on;

subplot(2,1,2);
histogram(dsm.CIFB.xn(1,:),100, ...
    'DisplayName','Integrator 1');
hold on;
histogram(dsm.CIFB.xn(2,:),100, ...
    'DisplayName','Integrator 2');
title('CIFB: Scaled State Distribution');
xlabel('Normalized State');
ylabel('Count');
legend('Location','best');
grid on;

%% 7. SQNR comparison
figure(5); clf;

plot(dsm.CIFF.amp,dsm.CIFF.snr,'ob-', ...
    'LineWidth',1,'DisplayName','CIFF Simulated');
hold on;

plot(dsm.CIFB.amp,dsm.CIFB.snr,'sr-', ...
    'LineWidth',1,'DisplayName','CIFB Simulated');

if n_lev == 2

    plot(dsm.CIFF.amp_pred,dsm.CIFF.snr_pred,'b--', ...
        'DisplayName','CIFF Predicted');

    plot(dsm.CIFB.amp_pred,dsm.CIFB.snr_pred,'r--', ...
        'DisplayName','CIFB Predicted');
end

xlabel('Input Level (dBFS)');
ylabel('SQNR (dB)');
title('SQNR vs Input Level');
legend('Location','best');
grid on;

%% 8. Scaled state maxima comparison
figure(6); clf;

maxima = [
    dsm.CIFF.xmax(:).';
    dsm.CIFB.xmax(:).'
];

bar(maxima);

set(gca,'XTickLabel',forms);
xlabel('Topology');
ylabel('Maximum Absolute State');
title('Scaled Integrator State Maxima');
legend('Integrator 1','Integrator 2', ...
    'Location','best');
grid on;

%% 9. Print comparison summary
fprintf('\n========== DSM COMPARISON ==========\n');

fprintf('Order : %d\n',order);
fprintf('OSR   : %d\n',OSR);
fprintf('N     : %d\n',N);
fprintf('Hinf  : %.2f\n',hInf);
fprintf('xLim  : [%.3f, %.3f]\n',xLim(1),xLim(2));

for k = 1:length(forms)

    form = forms{k};
    r = dsm.(form);

    fprintf('\n========== %s ==========\n',form);

    fprintf('umax (scaleABCD): %.6f\n',r.umax);
    fprintf('Peak SQNR: %.2f dB\n',r.peak_snr);
    fprintf('Peak amplitude: %.2f dBFS\n',r.peak_amp);

    fprintf('\nUnscaled State Maxima:\n');
    for i = 1:length(r.xmax0)
        fprintf('  xmax0(%d) = %.6f\n',i,r.xmax0(i));
    end

    fprintf('\nScaled State Maxima:\n');
    for i = 1:length(r.xmax)
        fprintf('  xmax(%d) = %.6f\n',i,r.xmax(i));
    end

    fprintf('\nUnscaled Coefficients:\n');

    for i = 1:length(r.coefficients.a)
        fprintf('  a(%d) = %.6f\n', ...
            i,r.coefficients.a(i));
    end

    for i = 1:length(r.coefficients.b)
        fprintf('  b(%d) = %.6f\n', ...
            i,r.coefficients.b(i));
    end

    for i = 1:length(r.coefficients.c)
        fprintf('  c(%d) = %.6f\n', ...
            i,r.coefficients.c(i));
    end

    fprintf('  g = ');
    fprintf('%.6f ',r.coefficients.g);
    fprintf('\n');

    fprintf('\nScaled Coefficients:\n');

    for i = 1:length(r.coefficients.as)
        fprintf('  as(%d) = %.6f\n', ...
            i,r.coefficients.as(i));
    end

    for i = 1:length(r.coefficients.bs)
        fprintf('  bs(%d) = %.6f\n', ...
            i,r.coefficients.bs(i));
    end

    for i = 1:length(r.coefficients.cs)
        fprintf('  cs(%d) = %.6f\n', ...
            i,r.coefficients.cs(i));
    end

    fprintf('  gs = ');
    fprintf('%.6f ',r.coefficients.gs);
    fprintf('\n');

    fprintf('\nScaled ABCD Matrix:\n');
    disp(r.ABCDs);

    fprintf('\nScaled NTF:\n');
    disp(r.NTFs);

    fprintf('\nScaled STF:\n');
    disp(r.STFs);

end

fprintf('\nDone.\n');

end

