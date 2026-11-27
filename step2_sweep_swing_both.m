%% step2_sweep_swing_both.m  -  Step 2: clip BOTH integrator outputs at once
% Tests the (Vmax1, Vmax2) pairs you list, at several input amplitudes, and compares each
% against the unclipped result at the same amplitude. The model must be SAVED before running.
clearvars;  close all;  clc;
step0_params;

%% ---- Setup (edit here) --------------------------------------------------------------------
A1dB  = 50;  A2dB = 40;                % DC gains chosen in step 1
pairs = [0.6  0.3;                     % [Vmax1 Vmax2], x Vref differential, one row per case
    0.65 0.35;
    0.7  0.4;
    0.6  0.25;
    0.55 0.3];
AdBFS = [-3 -2];                       % input amplitudes to test
maxDrop = 0.5;                         % pass if SNDR is within this of the unclipped value (dB)

% Optional: also apply the step-2 settling specs (set useSettling = false for ideal settling)
useSettling = false;
Vref = 1.0;  Tint = 0.9*Ts/2;
GBW = [100e3 30e3];  SR = [0.07e6 0.01e6];     % integrator 1, integrator 2
%% -------------------------------------------------------------------------------------------

% Settling specs -> model parameters (only used if useSettling = true)
g = [g1 g2];  cp = [cp1 cp2];  NtauS = [inf inf];  cS = [inf inf];
if useSettling
    for i = 1:2
        tau = 1/(2*pi*GBW(i)/(1 + g(i) + cp(i)));      % tau = 1/(2*pi*beta*GBW)
        NtauS(i) = Tint/tau;  cS(i) = SR(i)*tau/Vref;
    end
end

% Runs: for each amplitude, one unclipped reference + one run per pair
np = size(pairs, 1);  na = numel(AdBFS);
in = Simulink.SimulationInput.empty;  meta = zeros(0, 2);      % [amplitude index, pair index (0 = ref)]
for a = 1:na
    for p = 0:np
        s = Simulink.SimulationInput(mdl);
        s = s.setVariable('A1', 10^(A1dB/20));   s = s.setVariable('A2', 10^(A2dB/20));
        s = s.setVariable('Ain', FS*10^(AdBFS(a)/20));
        s = s.setVariable('Ntau1', NtauS(1));    s = s.setVariable('c1', cS(1));
        s = s.setVariable('Ntau2', NtauS(2));    s = s.setVariable('c2', cS(2));
        if p > 0
            s = s.setVariable('Vmax1', pairs(p,1));
            s = s.setVariable('Vmax2', pairs(p,2));
        end
        in(end+1) = s;  meta(end+1, :) = [a p];                %#ok<SAGROW>
    end
end
outs = parsim(in, 'ShowProgress', 'on', 'TransferBaseWorkspaceVariables', 'on');

ref = nan(1, na);  SNDR = nan(np, na);  mx = nan(np, 2, na);
for j = 1:numel(outs)
    if ~isempty(outs(j).ErrorMessage), warning(outs(j).ErrorMessage); continue; end
    v = getsig(outs(j), 'simout');
    r = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
    a = meta(j,1);  p = meta(j,2);
    if p == 0
        ref(a) = r.SNDR;
    else
        SNDR(p, a) = r.SNDR;
        x = getsig(outs(j), 'x1');  mx(p,1,a) = max(abs(x(Ntr+1:end)));
        x = getsig(outs(j), 'x2');  mx(p,2,a) = max(abs(x(Ntr+1:end)));
    end
end
clear outs

% Report
if useSettling, st = 'with step-2 settling specs'; else, st = 'ideal settling'; end
fprintf('Both integrators clipped at once (A1/A2 = %d/%d dB, %s)\n', A1dB, A2dB, st);
for a = 1:na
    fprintf('\n%g dBFS   (unclipped reference: %.1f dB)\n', AdBFS(a), ref(a));
    fprintf('   Vmax1   Vmax2    SNDR    drop    result\n');
    for p = 1:np
        drop = ref(a) - SNDR(p,a);
        if drop <= maxDrop, res = 'PASS'; else, res = 'FAIL'; end
        fprintf('   %5.2f   %5.2f   %6.1f   %5.1f    %s\n', pairs(p,1), pairs(p,2), SNDR(p,a), drop, res);
    end
end

% Plot: SNDR drop for each pair and amplitude
figure;
lbl = categorical(compose('%.2f / %.2f', pairs(:,1), pairs(:,2)));
lbl = reordercats(lbl, cellstr(lbl));
bar(lbl, ref - SNDR);  grid on;  hold on
yline(maxDrop, '--r', sprintf('%.1f dB', maxDrop));
xlabel('V_{max1} / V_{max2}  (x V_{ref}, differential)');  ylabel('SNDR drop vs unclipped (dB)');
legend([compose('%g dBFS', AdBFS), {''}], 'Location', 'northeast');
title('Both integrators clipped at once');
