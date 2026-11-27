% RUN_DSM_TEST  Build the Simulink delta-sigma model and check it against
% the Delta-Sigma Toolbox's simulateDSM.
%
% Requirements: Schreier's Delta-Sigma Toolbox on the MATLAB path, Simulink,
% and build_dsm_model.m in the same folder.

clear; clc; close all;

%% Specs (same as dsm_ntf.m)
order = 2;
OSR   = 512;
N     = 16384;
n_lev = 2;
opt   = 1;
hInf  = 1.5;
form  = 'CIFF';
swing = 0.5;                       % same as scaleABCD call in dsm_ntf.m

fB    = ceil(N/(2*OSR));
ftest = max(3, floor(0.5*fB));     % coherent tone (integer number of cycles)
amp   = 0.5;                       % input amplitude, full scale = 1
mdl   = 'dsm_ideal';

%% Rebuild the design with the toolbox (full precision, no rounding)
ntf  = synthesizeNTF(order, OSR, opt, hInf);
[a, g, b, c] = realizeNTF(ntf, form);
ABCD = stuffABCD(a, g, b, c, form);
[ABCDs, umax] = scaleABCD(ABCD, n_lev, [], swing);
[as, gs, bs, cs] = mapABCD(ABCDs, form);

fprintf('Scaled coefficients (compare with your printout):\n');
fprintf('  as = [%s]\n', num2str(as(:).', '%.6f '));
fprintf('  bs = [%s]\n', num2str(bs(:).', '%.6f '));
fprintf('  cs = [%s]\n', num2str(cs(:).', '%.6f '));
fprintf('  gs = %.6f\n', gs);
fprintf('  umax = %.4f, test amplitude = %.4f\n', umax, amp);
if amp > umax
    warning('Test amplitude exceeds umax; lower amp.');
end

%% Reference: toolbox simulation
t = 0:N-1;
u = amp * sin(2*pi*ftest/N * t);
[v_ref, ~, xmax_ref] = simulateDSM(u, ABCDs, n_lev);
v_ref = v_ref(:).';

%% Simulink model
build_dsm_model(ABCDs, mdl, N, ftest, amp);
out  = sim(mdl);
v_sl = out.v_sl(:).';

%% Compare
nmis = sum(v_sl ~= v_ref);
fprintf('\nBitstream mismatches vs simulateDSM: %d of %d samples\n', nmis, N);
fprintf('(A few late mismatches can occur from floating-point ordering; \n');
fprintf(' what matters is that the spectra and SNR agree.)\n');

w = ds_hann(N); w = w(:).';
spec_ref = fft(v_ref .* w) / (N/4);
spec_sl  = fft(v_sl  .* w) / (N/4);

snr_ref = calculateSNR(spec_ref(1:fB+1), ftest);
snr_sl  = calculateSNR(spec_sl(1:fB+1),  ftest);

fprintf('\nSNR in band (bins 0..%d), tone at bin %d, amp %.2f:\n', fB, ftest, amp);
fprintf('  simulateDSM : %.2f dB\n', snr_ref);
fprintf('  Simulink    : %.2f dB\n', snr_sl);

if abs(snr_ref - snr_sl) < 1.0
    fprintf('\nPASS: Simulink model matches the toolbox.\n');
else
    fprintf('\nFAIL: SNR differs by %.2f dB. Check the plots and send me the output.\n', ...
        abs(snr_ref - snr_sl));
end

%% Plots
f = (0:N/2-1) / N;                 % normalized frequency (cycles/sample)

figure(1); clf;
semilogx(f(2:end), dbv(spec_ref(2:N/2)), 'b'); hold on;
semilogx(f(2:end), dbv(spec_sl(2:N/2)),  'r--');
xline(fB/N, 'k:', 'fB');
grid on; ylim([-160 0]);
xlabel('Normalized frequency (cycles/sample)'); ylabel('dBFS');
legend('simulateDSM', 'Simulink', 'Location', 'southeast');
title('Output spectrum: toolbox vs Simulink');

figure(2); clf;
n = 1:120;
stairs(n, u(n), 'g'); hold on;
stairs(n, v_sl(n), 'b');
grid on; xlabel('Sample'); ylabel('Amplitude');
legend('input u', 'output v (Simulink)');
title('Time domain (first 120 samples)');