%% step2_sweep_swing.m  -  Step 2: opamp output swing (integrator output clipping)
% Clips one integrator's output at +/-Vmax (units of Vref, differential) and finds the smallest
% swing that does not hurt SNDR, at -3 dBFS and at -2 dBFS (near the max stable input).
% Settling is ideal here; the model must be SAVED before running.
clearvars;  close all;  clc;
step0_params;

%% ---- Setup (edit here) --------------------------------------------------------------------
A1dB  = 50;  A2dB = 40;                   % DC gains chosen in step 1
V1    = [0.4 0.5 0.55 0.6 0.65 0.7];      % integrator 1 swing limits to try (x Vref)
V2    = [0.15 0.2 0.25 0.3 0.35 0.4];     % integrator 2 swing limits to try (x Vref)
AdBFS = [-3 -2];                          % test amplitudes
target = 100;                             % pass line (<= ~1 dB below the step-1 point)
%% -------------------------------------------------------------------------------------------

cases = [ones(numel(V1),1) V1(:); 2*ones(numel(V2),1) V2(:)];   % [integrator Vmax]
nc = size(cases, 1);  na = numel(AdBFS);
in = repmat(Simulink.SimulationInput(mdl), nc*na, 1);
for a = 1:na
    for i = 1:nc
        j = (a-1)*nc + i;
        in(j) = in(j).setVariable('A1', 10^(A1dB/20));
        in(j) = in(j).setVariable('A2', 10^(A2dB/20));
        in(j) = in(j).setVariable('Ain', FS*10^(AdBFS(a)/20));
        in(j) = in(j).setVariable(sprintf('Vmax%d', cases(i,1)), cases(i,2));
    end
end
outs = parsim(in, 'ShowProgress', 'on', 'TransferBaseWorkspaceVariables', 'on');

SNDR = nan(nc, na);
for j = 1:numel(outs)
    if ~isempty(outs(j).ErrorMessage), warning(outs(j).ErrorMessage); continue; end
    v = getsig(outs(j), 'simout');
    r = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
    SNDR(mod(j-1, nc) + 1, ceil(j/nc)) = r.SNDR;
end
clear outs

figure;
for w = 1:2
    subplot(1,2,w);
    rows = cases(:,1) == w;
    plot(cases(rows,2), SNDR(rows,:), 'o-');  grid on;  hold on
    yline(target, '--r', sprintf('%d dB', target));
    xlabel(sprintf('Integrator %d swing limit V_{max} (x V_{ref}, differential)', w));
    ylabel('SNDR (dB)');  title(sprintf('Integrator %d output clipping', w));
    legend(compose('%g dBFS', AdBFS), 'Location', 'southeast');
end

for w = 1:2
    rows = find(cases(:,1) == w);
    fprintf('\nIntegrator %d (other integrator unclipped):\n', w);
    disp(array2table([cases(rows,2) round(SNDR(rows,:), 1)], ...
        'VariableNames', [{'Vmax'}, compose('SNDR_%gdBFS', AdBFS)]));
    ok = all(SNDR(rows,:) >= target, 2);
    k1 = find(ok, 1);
    if ~isempty(k1) && all(ok(k1:end))
        fprintf('  Needs Vmax >= %.2f x Vref differential (= +/-%.2f x Vref per side)\n', ...
            cases(rows(k1),2), cases(rows(k1),2)/2);
    end
end