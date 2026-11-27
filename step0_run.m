%% step0_run.m  -  Step 0: ideal baseline at -3 dBFS, with expected values for comparison
clearvars;  close all;  clc;
step0_params;

out = sim(mdl);

%% 1. Quantizer output sanity check
v = getsig(out, 'simout');
lv = unique(v);
fprintf('Quantizer levels: %s  (expected: -1 1)\n', mat2str(lv'));
assert(numel(v) >= Ntr + Nfft, 'simout has %d samples, need %d', numel(v), Ntr + Nfft);
v = v(Ntr+1:end);

%% 2. Modulator output, ideal brick-wall filter (the reference for all later steps)
figure;  r = dsm_sndr(v, fs, OSR, fin, FS, true);

%% 3. Swings
sw = nan(1,3);  nm = {'x1','x2','yq'};
figure;
for i = 1:3
    s = getsig(out, nm{i});  s = s(Ntr+1:end);
    sw(i) = max(abs(s));
    subplot(1,3,i);  histogram(s, 200);  grid on
    title(sprintf('%s: max|.| = %.3f', nm{i}, sw(i)));
end

%% 4. End-to-end after CIC (sine fit)
[yc, tc] = getsig(out, 'dsmout');
if isempty(tc), tc = (0:numel(yc)-1)'*R*Ts; end
keep = tc >= (Ntr + 5*R)*Ts;
yc = yc(keep)/(R*M)^Ncic;  tc = tc(keep);
Af = [sin(2*pi*fin*tc), cos(2*pi*fin*tc), ones(size(tc))];
c  = Af\yc;  res = yc - Af*c;
Afit  = hypot(c(1), c(2));
droop = abs(sin(pi*fin*R*M/fs)/(R*M*sin(pi*fin/fs)))^Ncic;
SNDR_cic = 10*log10((Afit^2/2)/mean(res.^2));

%% 5. Report vs expected (expected = independent Python replica of this model)
words = {'CHECK', 'PASS'};
chk = @(x, lo, hi) words{1 + (x >= lo && x <= hi)};
fprintf('\n================ STEP 0 BASELINE ================\n');
fprintf('fin = %.4f Hz, Ain = %.3f (%.2f dBFS measured)\n', fin, Ain, r.AdBFS);
fprintf('%-28s %9s %15s  %s\n', 'Quantity', 'Measured', 'Expected', '');
fprintf('%-28s %9.2f %15s  %s\n', 'SNDR, ideal filter (dB)', r.SNDR, '100.5 - 103.5', chk(r.SNDR, 100.5, 103.5));
fprintf('%-28s %9.2f %15s\n',     'SNR (dB)', r.SNR, '');
fprintf('%-28s %9.1f %15s\n',     'HD3 (dBc)', r.HD3, '');
fprintf('%-28s %9.3f %15s  %s\n', 'max|x1|', sw(1), '0.56 - 0.62', chk(sw(1), 0.56, 0.62));
fprintf('%-28s %9.3f %15s  %s\n', 'max|x2|', sw(2), '0.24 - 0.30', chk(sw(2), 0.24, 0.30));
fprintf('%-28s %9.3f %15s  %s\n', 'max|yq|', sw(3), '1.15 - 1.40', chk(sw(3), 1.15, 1.40));
fprintf('%-28s %9.4f %15.4f  %s\n', 'CIC fitted amplitude', Afit, Ain*droop, chk(Afit, 0.99*Ain*droop, 1.01*Ain*droop));
fprintf('%-28s %9.2f %15s\n',     'SNDR after CIC (dB)', SNDR_cic, '~110 (optimistic)');
fprintf('=================================================\n');
