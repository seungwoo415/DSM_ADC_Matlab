%% step2_sweep_settling.m  -  Step 2: settling (GBW) and slew rate of one integrator's opamp
% Model: each integrator = MATLAB Function block (int_step code) + Unit Delay, fed by a
% Constant [A g cp Ntau c Vmax]. The model must be SAVED before running.
clearvars;  close all;  clc;
step0_params;

%% ---- Setup (edit here) --------------------------------------------------------------------
A1dB = 50;  A2dB = 40;                 % DC gains chosen in step 1 (both finite in every run)
which    = 1;                          % integrator under test (the other settles ideally)
cList    = [0.06 0.1 0.12 0.25 0.5];   % OTA linear range at the output, SR*tau/Vref
NtauList = [6 8 10 12 15 20];          % time constants per integration phase
target   = 100;                        % pass line: <= ~1 dB below the step-1 point (100.9 dB)
budget   = 96;                         % non-thermal budget line
%% -------------------------------------------------------------------------------------------

[Cg, Ng] = ndgrid(cList, NtauList);
n  = numel(Cg);
in = repmat(Simulink.SimulationInput(mdl), n + 1, 1);
for i = 1:n + 1
    in(i) = in(i).setVariable('A1', 10^(A1dB/20));
    in(i) = in(i).setVariable('A2', 10^(A2dB/20));
    if i <= n
        in(i) = in(i).setVariable(sprintf('c%d', which),    Cg(i));
        in(i) = in(i).setVariable(sprintf('Ntau%d', which), Ng(i));
    end                                % run n+1: ideal settling = step-1 reference
end
outs = parsim(in, 'ShowProgress', 'on', 'TransferBaseWorkspaceVariables', 'on');

SNDR = nan(n+1, 1);  HD3 = SNDR;  mx = nan(n+1, 2);
for i = 1:n + 1
    if ~isempty(outs(i).ErrorMessage), warning(outs(i).ErrorMessage); continue; end
    v = getsig(outs(i), 'simout');
    r = dsm_sndr(v(Ntr+1:end), fs, OSR, fin, FS);
    SNDR(i) = r.SNDR;  HD3(i) = r.HD3;
    x = getsig(outs(i), 'x1');  mx(i,1) = max(abs(x(Ntr+1:end)));
    x = getsig(outs(i), 'x2');  mx(i,2) = max(abs(x(Ntr+1:end)));
end
clear outs
ref  = SNDR(end);
S2   = reshape(SNDR(1:n), size(Cg));
H2   = reshape(HD3(1:n),  size(Cg));
fprintf('Reference (A1 = %d dB, A2 = %d dB, ideal settling): SNDR %.2f dB  (step 1 / Python: ~100.9)\n', ...
        A1dB, A2dB, ref);

%% Map
figure;
imagesc(NtauList, cList, S2);  axis xy;  colorbar;  colormap(parula);
yticks(cList);  xticks(NtauList);
xlabel('N_\tau = integration-phase length / \tau');
ylabel('c = SR\cdot\tau / V_{ref}  (OTA linear range at output)');
title(sprintf('Integrator %d settling: SNDR (dB) at -3 dBFS  (A1/A2 = %d/%d dB)', which, A1dB, A2dB));
for i = 1:n
    col = 'k';  if S2(i) < target, col = 'r'; end
    text(Ng(i), Cg(i), sprintf('%.1f', S2(i)), 'HorizontalAlignment', 'center', ...
         'Color', col, 'FontWeight', 'bold');
end

%% Tables
fprintf('\nSNDR (dB): rows = c, columns = Ntau\n');
disp(array2table(round(S2, 1), 'RowNames', compose('c=%.2f', cList), ...
                 'VariableNames', compose('N%d', NtauList)));
fprintf('HD3 (dBc): rows = c, columns = Ntau\n');
disp(array2table(round(H2, 1), 'RowNames', compose('c=%.2f', cList), ...
                 'VariableNames', compose('N%d', NtauList)));

NtauMin = nan(size(cList));
Pbudget = 10^(-budget/10);
fprintf('Smallest Ntau that stays >= %d dB (for this and every larger Ntau):\n', target);
for j = 1:numel(cList)
    k1 = find(S2(j,:) >= target, 1);
    if ~isempty(k1) && all(S2(j, k1:end) >= target)
        NtauMin(j) = NtauList(k1);
        left = 100*(Pbudget - 10^(-S2(j,k1)/10))/Pbudget;
        fprintf('  c = %.2f : Ntau >= %2d  (SNDR %.1f dB, %.0f%% of non-thermal budget left)\n', ...
                cList(j), NtauMin(j), S2(j,k1), left);
    else
        fprintf('  c = %.2f : not reached within Ntau <= %d\n', cList(j), NtauList(end));
    end
end

%% Convert to circuit numbers (EXAMPLE values: update when Vref and capacitors are fixed)
% Region-independent: the input pair's operating point enters only through gm/ID.
%   class-A diff pair: I_tail = Imax, each device carries I_tail/2  ->  I_tail/gm = 2/(gm/ID)
%   c   = SR*tau/Vref = I_tail/(beta*gm*Vref) = 2/((gm/ID)*beta*Vref)
%   tau = Tint/Ntau,  gm = CLeff/(beta*tau),  I_tail = 2*gm/(gm/ID)
% gm/ID ~ 25 /V weak inversion, ~10-15 /V moderate, ~5 /V strong inversion (Vov ~ 0.4 V)
Tint  = 0.9*Ts/2;          % integration phase: half period minus non-overlap / comparator time
Vref  = 1.0;               % differential reference (V)
gmID  = [25 15 10 7 5];    % input-pair gm/ID values to compare (1/V)
% per-side capacitors of the integrator under test (integrator 1 example)
Ci = 1.25e-12;  Cs = 0.5e-12;  Cp = cp1*Ci;  CL = 0.55e-12;
beta  = Ci/(Ci + Cs + Cp);
CLeff = CL + (Cs + Cp)*Ci/(Cs + Cp + Ci);
fprintf(['\nExample conversion, class-A diff pair (Vref = %.1f V, beta = %.2f, C_L,eff = %.2f pF, ' ...
         'T_int = %.0f us)\n'], Vref, beta, CLeff*1e12, Tint*1e6);
fprintf('  gm/ID   c (=2/(gmID*beta*Vref))  row used  Ntau   tau(us)   gm(uS)   I_tail(nA)\n');
for gi = gmID
    c_A = 2/(gi*beta*Vref);
    j   = find(cList <= c_A, 1, 'last');  if isempty(j), j = 1; end   % conservative row
    Nreq = NtauMin(j);
    if isnan(Nreq)
        fprintf('  %5.0f   %8.3f                 %5.2f    (not reached; extend NtauList)\n', gi, c_A, cList(j));
        continue
    end
    tau = Tint/Nreq;  gm = CLeff/(beta*tau);  It = 2*gm/gi;
    fprintf('  %5.0f   %8.3f                 %5.2f   %4g   %7.2f   %7.2f   %9.0f\n', ...
            gi, c_A, cList(j), Nreq, tau*1e6, gm*1e6, It*1e9);
end
fprintf('  (class-AB: c is large -> use the c = %.2f row; its quiescent current is set separately)\n', cList(end));
