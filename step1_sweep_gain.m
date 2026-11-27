%% step1_sweep_gain.m  -  Step 1: SNDR / SNR / HD3 vs opamp DC gain, one integrator at a time
% Before running: Discrete Filter blocks use the A/g/cp expressions (see step 1 instructions)
% and the model is SAVED.
clearvars;  close all;  clc;
step0_params;                                % ideal defaults: A1 = A2 = inf

AdB    = [20 25 30 35 40 45 50 60 70];
budget = 96;                                 % noise-free SNDR budget line (dB) at -3 dBFS
res    = nan(2, numel(AdB), 3);              % [integrator, gain, (SNDR SNR HD3)]

for which = 1:2
    in = repmat(Simulink.SimulationInput(mdl), numel(AdB), 1);
    for i = 1:numel(AdB)
        in(i) = in(i).setVariable(sprintf('A%d', which), 10^(AdB(i)/20));
    end
    outs = parsim(in, 'ShowProgress', 'on', 'TransferBaseWorkspaceVariables', 'on');
    for i = 1:numel(outs)
        if ~isempty(outs(i).ErrorMessage), warning(outs(i).ErrorMessage); continue; end
        v = getsig(outs(i), 'simout');
        r = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
        res(which, i, :) = [r.SNDR r.SNR r.HD3];
    end
    if which == 1                            % integrator 1 spectra at low / medium / high gain
        figure(2);  clf
        for i = find(ismember(AdB, [20 35 70]))
            v = getsig(outs(i), 'simout');
            dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS, true);  hold on
        end
        legend('A1 = 20 dB', '', 'A1 = 35 dB', '', 'A1 = 70 dB', '', 'Location', 'northwest');
        xlim([0.1 fs/2]);
        title('Integrator 1 leakage: low-frequency noise floor flattens as A1 drops')
    end
end

% Ideal reference (A1 = A2 = inf) - must reproduce step 0 (~101.7 dB)
out0 = sim(mdl);
v = getsig(out0, 'simout');  r0 = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
fprintf('Ideal check: SNDR %.2f dB (step 0 gave 101.74)\n', r0.SNDR);

figure(1);
tl = {'SNDR (dB)', 'SNR (dB)', 'HD3 (dBc)'};
for m = 1:3
    subplot(1,3,m);
    plot(AdB, res(1,:,m), 'o-', AdB, res(2,:,m), 's-');  grid on;  hold on
    if m == 1
        yline(r0.SNDR, ':', 'ideal');  yline(budget, '--r', sprintf('budget %d dB', budget));
    end
    xlabel('Opamp DC gain (dB)');  title(tl{m});
end
legend('integrator 1 finite A', 'integrator 2 finite A', 'Location', 'southeast');

T = table(AdB(:), res(1,:,1)', res(1,:,2)', res(1,:,3)', res(2,:,1)', res(2,:,2)', res(2,:,3)', ...
    'VariableNames', {'A_dB','SNDR_int1','SNR_int1','HD3_int1','SNDR_int2','SNR_int2','HD3_int2'});
disp(T);
for which = 1:2
    ok = find(res(which,:,1) >= budget, 1);
    if ~isempty(ok)
        fprintf('Integrator %d meets the %d dB budget from A = %d dB\n', which, budget, AdB(ok));
    end
end