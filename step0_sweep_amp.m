%% step0_sweep_amp.m  -  Step 0: SNDR and swings vs input amplitude (peak SQNR, max stable amplitude)
clearvars;  close all;  clc;
step0_params;

AdBFS = [-60 -40 -20 -12 -9 -7 -5 -4 -3 -2 -1 -0.5];
in = repmat(Simulink.SimulationInput(mdl), numel(AdBFS), 1);
for i = 1:numel(AdBFS)
    in(i) = in(i).setVariable('Ain', FS*10^(AdBFS(i)/20));
end
outs = parsim(in, 'ShowProgress', 'on', 'TransferBaseWorkspaceVariables', 'on');

% parsim workers load the model FROM DISK: unsaved edits (e.g. new To Workspace blocks) are missing
logged = outs(1).who;
missing = setdiff({'simout','x1','x2','yq'}, logged);
if ~isempty(missing)
    error(['Signals missing from the parsim outputs: %s.\n' ...
        'parsim runs the SAVED copy of ''%s''. Save the model (Ctrl+S) and run again.'], ...
        strjoin(missing, ', '), mdl);
end

sndr = nan(size(AdBFS));  mx = nan(3, numel(AdBFS));  nm = {'x1','x2','yq'};
for i = 1:numel(outs)
    if ~isempty(outs(i).ErrorMessage), warning(outs(i).ErrorMessage); continue; end
    v = getsig(outs(i), 'simout');
    r = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
    sndr(i) = r.SNDR;
    for j = 1:3
        s = getsig(outs(i), nm{j});  mx(j,i) = max(abs(s(Ntr+1:end)));
    end
end

[pk, ipk] = max(sndr);
figure;
subplot(2,1,1);  plot(AdBFS, sndr, 'o-');  grid on
xlabel('Input amplitude (dBFS)');  ylabel('SNDR (dB)');
title(sprintf('Peak SNDR %.1f dB at %.1f dBFS', pk, AdBFS(ipk)));
subplot(2,1,2);  plot(AdBFS, mx', 'o-');  grid on
xlabel('Input amplitude (dBFS)');  ylabel('max |.|  (units of Vref)');  legend(nm, 'Location', 'northwest');

disp(table(AdBFS(:), sndr(:), mx(1,:)', mx(2,:)', mx(3,:)', ...
    'VariableNames', {'AdBFS','SNDR','max_x1','max_x2','max_yq'}));
