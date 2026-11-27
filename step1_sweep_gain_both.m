%% step1_sweep_gain_both.m  -  Step 1: SNDR / SNR / HD3 with BOTH opamps finite at the same time
% Same outputs as step1_sweep_gain.m, but A1 and A2 are both finite in every run.
% Before running: Discrete Filter blocks use the A/g/cp expressions and the model is SAVED.
clearvars;  close all;  clc;
step0_params;

%% ---- Sweep setup (edit here) ------------------------------------------------------------
% mode = 'pairs' : check specific (A1, A2) combinations, listed in 'pairs' below
%        'equal' : A1 = A2 = AdB (same opamp design for both integrators)
%        'fixA2' : sweep A1 over AdB, A2 held at A2fix
%        'fixA1' : sweep A2 over AdB, A1 held at A1fix
mode  = 'pairs';
pairs = [35 30;                    % [A1_dB A2_dB], one row per run
         40 35;
         45 40;
         50 40;
         50 45;
         60 50];
AdB   = [20 25 30 35 40 45 50 60 70];
A1fix = 50;
A2fix = 40;
budget = 96;                       % noise-free SNDR budget line (dB) at -3 dBFS
%% -----------------------------------------------------------------------------------------

switch mode
    case 'pairs', A1dB = pairs(:,1)';  A2dB = pairs(:,2)';
    case 'equal', A1dB = AdB;          A2dB = AdB;
    case 'fixA2', A1dB = AdB;          A2dB = A2fix*ones(size(AdB));
    case 'fixA1', A1dB = A1fix*ones(size(AdB));  A2dB = AdB;
    otherwise,    error('Unknown mode ''%s''', mode);
end
n    = numel(A1dB);
lbl  = compose('%d/%d', A1dB(:), A2dB(:))';           % x-axis labels "A1/A2"

%% Simulate all cases in parallel
in = repmat(Simulink.SimulationInput(mdl), n, 1);
for i = 1:n
    in(i) = in(i).setVariable('A1', 10^(A1dB(i)/20));
    in(i) = in(i).setVariable('A2', 10^(A2dB(i)/20));
end
outs = parsim(in, 'ShowProgress', 'on', 'TransferBaseWorkspaceVariables', 'on');

res = nan(n, 3);                                       % [SNDR SNR HD3]
for i = 1:n
    if ~isempty(outs(i).ErrorMessage), warning(outs(i).ErrorMessage); continue; end
    v = getsig(outs(i), 'simout');
    r = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
    res(i,:) = [r.SNDR r.SNR r.HD3];
end

% Spectra for the lowest-gain, middle and highest-gain cases
figure(2);  clf
[~, ord] = sort(A1dB + A2dB);
show = unique(ord([1 ceil(n/2) n]), 'stable');
leg = {};
for i = show
    v = getsig(outs(i), 'simout');
    dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS, true);  hold on
    leg = [leg, {sprintf('A1/A2 = %s dB', lbl{i}), ''}]; %#ok<AGROW>
end
legend(leg, 'Location', 'northwest');  xlim([0.1 fs/2]);
title('Both opamps finite: low-frequency noise floor vs gain')
clear outs                                             % keep later parsim transfers small

%% Ideal reference (A1 = A2 = inf) - must reproduce step 0 (~101.7 dB)
out0 = sim(mdl);
v = getsig(out0, 'simout');  r0 = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
fprintf('Ideal check: SNDR %.2f dB (step 0 gave 101.74)\n', r0.SNDR);

%% Budget accounting (powers relative to the signal; errors add as powers)
Pq      = 10^(-r0.SNDR/10);                            % ideal quantization error
Ptot    = 10.^(-res(:,1)/10);                          % total error with finite gains
Pleak   = max(Ptot - Pq, eps);                         % added by the finite gains
Pbudget = 10^(-budget/10);                             % non-thermal share
Pleft   = Pbudget - Ptot;                              % left for step 2 and later
leak_dBc = 10*log10(Pleak);
left_dBc = 10*log10(max(Pleft, eps));
left_pct = 100*Pleft/Pbudget;

%% Plots
x = 1:n;
figure(1);
tl = {'SNDR (dB)', 'SNR (dB)', 'HD3 (dBc)'};
for m = 1:3
    subplot(1,3,m);
    plot(x, res(:,m), 'o-');  grid on;  hold on
    if m == 1
        yline(r0.SNDR, ':', 'ideal');  yline(budget, '--r', sprintf('budget %d dB', budget));
    end
    xticks(x);  xticklabels(lbl);  xtickangle(45);
    xlabel('A1 / A2 (dB)');  title(tl{m});
end
sgtitle(sprintf('Both opamps finite (mode: %s)', mode));

%% Table
T = table(A1dB(:), A2dB(:), res(:,1), res(:,2), res(:,3), leak_dBc, left_dBc, left_pct, ...
    'VariableNames', {'A1_dB','A2_dB','SNDR','SNR','HD3','added_dBc','left_dBc','left_pct'});
disp(T);
fprintf(['added_dBc : error power added by the finite gains (relative to the signal)\n' ...
         'left_dBc  : non-thermal budget (-%d dBc) still free for step 2 and later\n' ...
         'left_pct  : the same, as %% of the non-thermal budget (negative = over budget)\n\n'], budget);

pass = res(:,1) >= budget;
for i = 1:n
    if pass(i), s = 'PASS'; else, s = 'FAIL'; end
    fprintf('A1 = %2d dB, A2 = %2d dB : SNDR %6.2f dB  %s  (%.0f%% of budget left)\n', ...
            A1dB(i), A2dB(i), res(i,1), s, left_pct(i));
end
