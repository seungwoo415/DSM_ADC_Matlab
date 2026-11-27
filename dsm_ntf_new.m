
function dsm = dsm_ntf_new()

clc;
close all;

%% ============================================================
%  1. Specifications
% =============================================================

order = 2;
OSR = 512;
N = 16384;

n_lev = 2;
opt = 0;
hInf = 1.5;
form = 'CIFF';

% Dynamic-range scaling
xLim = [0.515, 2.17];

% Coefficient rounding
coeff_digits = 3;
g_digits = 6;

% Time-domain input signal (coherent FFT tone)
input_amp = undbv(-3);

fB = ceil(N/(2*OSR));
ftest = max(3,floor(0.5*fB));

t = 0:N-1;
u = input_amp*sin(2*pi*ftest/N*t);

% DC sweep settings
dc_inputs = linspace(-0.9,0.9,61);
N_dc = 10000;

% Numerical overload detection (not a physical swing limit)
overload_threshold = 100;

%% ============================================================
%  2. NTF Synthesis and CIFF Realization
% =============================================================

ntf_target = synthesizeNTF(order,OSR,opt,hInf);

[a,g,b,c] = realizeNTF(ntf_target,form);

ABCD = stuffABCD(a,g,b,c,form);

[ntf,stf] = calculateTF(ABCD);

figure(1); clf;
plotPZ(ntf);
title('Designed NTF: Poles and Zeros');

%% ============================================================
%  3. Dynamic-Range Scaling
% =============================================================

[ABCDs,umax] = scaleABCD(ABCD,n_lev,[],xLim);

[as,gs,bs,cs] = mapABCD(ABCDs,form);

[ntfs,stfs] = calculateTF(ABCDs);

%% ============================================================
%  4. Round Coefficients
% =============================================================

% Candidate 1: Precision-rounded coefficients
ar = round(as,coeff_digits);
br = round(bs,coeff_digits);
cr = round(cs,coeff_digits);
gr = 0;

% Preserve structural zeros and exact unity coefficients
br(bs == 0) = 0;
br(bs == 1) = 1;

ABCD_round = stuffABCD(ar,gr,br,cr,form);

[ntf_round,stf_round] = calculateTF(ABCD_round);

% Candidate 2: Simplified feedforward coefficients
% Only change the two integrator feedforward weights.
a_final = [2,2.2];

b_final = [0.4, 0, 1];
c_final = [0.4, 0.25];
g_final = 0;

ABCD_final = stuffABCD( ...
    a_final,g_final,b_final,c_final,form);

[ntf_final,stf_final] = calculateTF(ABCD_final);

%% ============================================================
%  5. Simulate All Implementations
% =============================================================

names = {'Unscaled','Scaled','Rounded','Final'};

ABCD_list = { ...
    ABCD, ...
    ABCDs, ...
    ABCD_round, ...
    ABCD_final};

NTF_list = { ...
    ntf, ...
    ntfs, ...
    ntf_round, ...
    ntf_final};

STF_list = { ...
    stf, ...
    stfs, ...
    stf_round, ...
    stf_final};

results = struct();

for k = 1:length(names)

    name = names{k};
    ABCD_k = ABCD_list{k};

    % Time-domain simulation
    [v,xn,xmax,y] = simulateDSM(u,ABCD_k,n_lev);

    % SQNR versus input amplitude
    [snr,amp] = simulateSNR( ...
        ABCD_k,OSR,[],0,n_lev);

    [peak_snr,peak_amp] = peakSNR(snr,amp);

    % Store
    results.(name).ABCD = ABCD_k;

    results.(name).NTF = NTF_list{k};
    results.(name).STF = STF_list{k};

    results.(name).v = v;
    results.(name).xn = xn;
    results.(name).xmax = xmax;
    results.(name).y = y;

    results.(name).snr = snr;
    results.(name).amp = amp;

    results.(name).peak_snr = peak_snr;
    results.(name).peak_amp = peak_amp;

end

%% ============================================================
%  6. Time-Domain Input/Output Comparison
% =============================================================

figure(2); clf;

for k = 1:length(names)

    name = names{k};

    subplot(2,2,k);

    stairs(t,u,'g','LineWidth',1);
    hold on;

    stairs(t,results.(name).v, ...
        'b','LineWidth',1);

    xlim([1200 1290]);
    ylim([-1.25 1.25]);

    xlabel('Sample Number');
    ylabel('Amplitude');

    title([name ' DSM']);
    legend('Input','Output','Location','best');
    grid on;

end

%% ============================================================
%  7. Integrator State Trajectories
% =============================================================

figure(3); clf;

for k = 1:length(names)

    name = names{k};
    xn = results.(name).xn;

    subplot(2,2,k);

    plot(t,xn(1,:),'DisplayName','Integrator 1');
    hold on;

    plot(t,xn(2,:),'DisplayName','Integrator 2');

    xlabel('Sample Number');
    ylabel('Normalized State');

    title([name ' State Trajectories']);
    legend('Location','best');
    grid on;

end

%% ============================================================
%  8. Integrator State Distributions
% =============================================================

figure(4); clf;

for k = 1:length(names)

    name = names{k};
    xn = results.(name).xn;

    subplot(2,2,k);

    histogram(xn(1,:),100, ...
        'DisplayName','Integrator 1');
    hold on;

    histogram(xn(2,:),100, ...
        'DisplayName','Integrator 2');

    xlabel('Normalized State');
    ylabel('Count');

    title([name ' State Distribution']);
    legend('Location','best');
    grid on;

end

%% ============================================================
%  9. Output Spectrum
% =============================================================

figure(5); clf;

for k = 1:length(names)

    name = names{k};
    v = results.(name).v;

    spec = fft(v.*ds_hann(N))/(N/4);

    subplot(2,2,k);

    plot(0:N/2-1, ...
        dbv(spec(1:N/2)));

    xlim([0 N/15]);

    xlabel('Frequency Bin');
    ylabel('Normalized Magnitude (dB)');

    title([name ' Output Spectrum']);
    grid on;

end

%% ============================================================
%  10. SQNR Comparison
% =============================================================

figure(6); clf;

colors = lines(length(names));

for k = 1:length(names)

    name = names{k};

    plot(results.(name).amp, ...
         results.(name).snr, ...
         'o-', ...
         'Color',colors(k,:), ...
         'LineWidth',1, ...
         'DisplayName',name);
    hold on;

end

% Ideal NTF-based prediction
if n_lev == 2

    [snr_pred,amp_pred] = predictSNR(ntfs,OSR);

    plot(amp_pred,snr_pred,'k--', ...
        'LineWidth',1.5, ...
        'DisplayName','Predicted (Scaled NTF)');

else

    snr_pred = [];
    amp_pred = [];

end

xlabel('Input Level (dBFS)');
ylabel('SQNR (dB)');
title('SQNR Comparison');
legend('Location','best');
grid on;

%% ============================================================
%  11. NTF and STF Frequency Responses
% =============================================================

w = linspace(0,pi,4096);
z = exp(1j*w);

figure(7); clf;

subplot(2,1,1);

for k = 1:length(names)

    name = names{k};

    H = evalTF(results.(name).NTF,z);

    plot(w/pi, ...
        20*log10(max(abs(H),1e-15)), ...
        'Color',colors(k,:), ...
        'LineWidth',1.2, ...
        'DisplayName',name);
    hold on;

end

xlabel('Normalized Frequency (\omega/\pi)');
ylabel('Magnitude (dB)');
title('NTF Comparison');
legend('Location','best');
grid on;

subplot(2,1,2);

for k = 1:length(names)

    name = names{k};

    H = evalTF(results.(name).STF,z);

    plot(w/pi, ...
        20*log10(max(abs(H),1e-15)), ...
        'Color',colors(k,:), ...
        'LineWidth',1.2, ...
        'DisplayName',name);
    hold on;

end

xlabel('Normalized Frequency (\omega/\pi)');
ylabel('Magnitude (dB)');
title('STF Comparison');
legend('Location','best');
grid on;

%% ============================================================
%  12. NTF Pole and Peak-Gain Checks
% =============================================================

for k = 1:length(names)

    name = names{k};

    H = evalTF(results.(name).NTF,z);

    poles_k = pole(results.(name).NTF);

    results.(name).Hinf = max(abs(H));
    results.(name).max_pole_radius = max(abs(poles_k));

    results.(name).linear_stable = ...
        all(abs(poles_k) < 1);

end

%% ============================================================
%  13. DC Input Sweep
% =============================================================

for k = 1:length(names)

    name = names{k};
    ABCD_k = results.(name).ABCD;

    maxima = NaN(order,length(dc_inputs));
    overloaded = false(1,length(dc_inputs));

    for j = 1:length(dc_inputs)

        u_dc = dc_inputs(j)*ones(1,N_dc);

        [~,~,xmax_dc] = ...
            simulateDSM(u_dc,ABCD_k,n_lev);

        if any(~isfinite(xmax_dc)) || ...
                any(xmax_dc > overload_threshold)

            overloaded(j) = true;

        else

            maxima(:,j) = xmax_dc(:);

        end

    end

    results.(name).dc_maxima = maxima;
    results.(name).dc_overloaded = overloaded;

end

figure(8); clf;

for k = 1:length(names)

    name = names{k};

    subplot(2,2,k);

    maxima = results.(name).dc_maxima;

    plot(dc_inputs,maxima(1,:),'b-', ...
        'LineWidth',1.2, ...
        'DisplayName','Integrator 1');
    hold on;

    plot(dc_inputs,maxima(2,:),'r-', ...
        'LineWidth',1.2, ...
        'DisplayName','Integrator 2');

    xlabel('Normalized DC Input');
    ylabel('Maximum Absolute State');

    title([name ' DC Sweep']);
    legend('Location','best');
    grid on;

end

%% ============================================================
%  14. Compare Rounded Designs Against Scaled Baseline
% =============================================================

baseline_ntf = evalTF(ntfs,z);
baseline_stf = evalTF(stfs,z);

for k = 1:length(names)

    name = names{k};

    Hntf = evalTF(results.(name).NTF,z);
    Hstf = evalTF(results.(name).STF,z);

    results.(name).ntf_error = ...
        max(abs(Hntf-baseline_ntf));

    results.(name).stf_error = ...
        max(abs(Hstf-baseline_stf));

    results.(name).bitstreams_equal = ...
        isequal(results.Scaled.v,results.(name).v);

end

%% ============================================================
%  15. Print Coefficient Comparison
% =============================================================

fprintf('\n========== CIFF COEFFICIENTS ==========\n');

fprintf('\nScaled:\n');
fprintf('a = '); fprintf('%.6f ',as); fprintf('\n');
fprintf('b = '); fprintf('%.6f ',bs); fprintf('\n');
fprintf('c = '); fprintf('%.6f ',cs); fprintf('\n');
fprintf('g = '); fprintf('%.6f ',gs); fprintf('\n');

fprintf('\nRounded:\n');
fprintf('a = '); fprintf('%.6f ',ar); fprintf('\n');
fprintf('b = '); fprintf('%.6f ',br); fprintf('\n');
fprintf('c = '); fprintf('%.6f ',cr); fprintf('\n');
fprintf('g = '); fprintf('%.6f ',gr); fprintf('\n');

fprintf('\nSimplified:\n');
fprintf('a = '); fprintf('%.6f ',a_final); fprintf('\n');
fprintf('b = '); fprintf('%.6f ',b_final); fprintf('\n');
fprintf('c = '); fprintf('%.6f ',c_final); fprintf('\n');
fprintf('g = '); fprintf('%.6f ',g_final); fprintf('\n');

%% ============================================================
%  16. Print Performance Comparison
% =============================================================

fprintf('\n========== PERFORMANCE COMPARISON ==========\n');

fprintf('%-12s %12s %12s %12s %12s\n', ...
    'Design','Peak SQNR','Peak dBFS','Hinf','Pole Radius');

for k = 1:length(names)

    name = names{k};
    r = results.(name);

    fprintf('%-12s %12.2f %12.2f %12.4f %12.6f\n', ...
        name, ...
        r.peak_snr, ...
        r.peak_amp, ...
        r.Hinf, ...
        r.max_pole_radius);

end

fprintf('\n========== ROUNDING VERIFICATION ==========\n');

fprintf('%-12s %14s %14s %12s\n', ...
    'Design','NTF Error','STF Error','Same Bits');

for k = 1:length(names)

    name = names{k};
    r = results.(name);

    fprintf('%-12s %14.3e %14.3e %12d\n', ...
        name, ...
        r.ntf_error, ...
        r.stf_error, ...
        r.bitstreams_equal);

end

fprintf('\n========== STATE MAXIMA ==========\n');

for k = 1:length(names)

    name = names{k};
    r = results.(name);

    fprintf('%-12s x1 = %.6f, x2 = %.6f\n', ...
        name,r.xmax(1),r.xmax(2));

end

%% ============================================================
%  17. Store Results
% =============================================================

dsm = struct();

dsm.specs = struct( ...
    'order',order, ...
    'OSR',OSR, ...
    'N',N, ...
    'nlev',n_lev, ...
    'hInf',hInf, ...
    'form',form, ...
    'xLim',xLim);

dsm.ntf_target = ntf_target;

dsm.umax = umax;

dsm.coefficients = struct( ...
    'a',a, 'g',g, 'b',b, 'c',c, ...
    'as',as, 'gs',gs, 'bs',bs, 'cs',cs, ...
    'ar',ar, 'gr',gr, 'br',br, 'cr',cr, ...
    'a_simple',a_final, ...
    'b_simple',b_final, ...
    'c_simple',c_final, ...
    'g_simple',g_final);

dsm.results = results;

dsm.u = u;
dsm.t = t;
dsm.dc_inputs = dc_inputs;

% Convenient direct access
dsm.ABCD = ABCD;
dsm.ABCDs = ABCDs;
dsm.ABCD_round = ABCD_round;
dsm.ABCD_simple = ABCD_final;

dsm.ntf = ntf;
dsm.stf = stf;

dsm.ntfs = ntfs;
dsm.stfs = stfs;

dsm.ntf_round = ntf_round;
dsm.stf_round = stf_round;

dsm.ntf_simple = ntf_final;
dsm.stf_simple = stf_final;

fprintf('\nDone.\n');

end

